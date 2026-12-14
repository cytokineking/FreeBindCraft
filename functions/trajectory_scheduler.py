# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.0
# Governed by the Ariax Bio Source-Available License 1.0 (see LICENSE).

"""Exact-length scheduling and crash-safe checkpoints for the optional cache.

The scheduler is independent of JAX. Its checkpoint reconciles progress with
the accepted filenames reported by the driver.
"""
from copy import deepcopy
from dataclasses import dataclass, field
import hashlib
import json
import os
from pathlib import Path
import re
import tempfile
import warnings

DEFAULT_TRAJECTORY_REPEATS = 5
DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS = 1
_PRESENTATION_ADVANCED_KEYS = frozenset({
    'save_design_trajectory_plots',
    'save_design_animations',
})
_BASE_OPERATIONAL_ADVANCED_KEYS = frozenset({
    'auto_multi_gpu',
    'gpu_ids',
    'design_workers',
    'workers_per_gpu',
    'max_workers_per_gpu',
    'worker_launch_stagger',
    'gpu_memory_cap',
    'af_params_dir',
    'dssp_path',
    'dalphaball_path',
})
_OPERATIONAL_ADVANCED_KEYS = _BASE_OPERATIONAL_ADVANCED_KEYS | _PRESENTATION_ADVANCED_KEYS


def _worker_bin_indices(bin_count, worker_id=None, worker_count=1):
    """Return the ordered subset of region indices owned by a worker."""
    if bin_count < 1:
        raise ValueError('bin_count must be positive')
    if worker_count is None or int(worker_count) <= 1 or worker_id is None:
        return list(range(bin_count))
    wid = int(worker_id)
    wcount = int(worker_count)
    if wid < 0 or wid >= wcount:
        raise ValueError('worker_id must be in [0, worker_count)')
    if wid < bin_count:
        return [i for i in range(bin_count) if i % wcount == wid]
    return [wid % bin_count]


@dataclass
class _Bin:
    low: int
    high: int
    attempted: int = 0
    successful: int = 0
    accepted: int = 0
    visited: set = field(default_factory=set)

    def next_length(self):
        # First cover the middle, then repeatedly choose the integer furthest
        # from the already sampled lengths. Ties go to the smaller length.
        if len(self.visited) == self.high - self.low + 1:
            self.visited.clear()
        if not self.visited:
            length = (self.low + self.high + 1) // 2
        else:
            length = max((n for n in range(self.low, self.high + 1)
                          if n not in self.visited),
                         key=lambda n: (min(abs(n - v) for v in self.visited), -n))
        self.visited.add(length)
        return length


class TrajectoryLengthScheduler:
    """Interleave regions until a visit reaches its accepted-design or attempt limit."""

    def __init__(self, min_length, max_length, remaining_designs, max_attempts=None,
                 *, attempts_per_visit=DEFAULT_TRAJECTORY_REPEATS,
                 accepted_per_visit=DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS,
                 worker_id=None, worker_count=1, bin_count=None):
        if min_length > max_length or remaining_designs < 1:
            raise ValueError("invalid length range or remaining design count")
        if max_attempts is not None and max_attempts < 1:
            raise ValueError("max_attempts must be positive")
        wcount = 1 if worker_count is None else int(worker_count)
        if wcount < 1:
            raise ValueError("worker_count must be positive")
        max_possible = min(4, max_length - min_length + 1)
        if bin_count is not None:
            if type(bin_count) is not int or not 1 <= bin_count <= max_possible:
                raise ValueError("invalid coordinator bin_count")
            count = bin_count
        else:
            target_regions = max(remaining_designs, wcount) if wcount > 1 else remaining_designs
            count = min(max_possible, target_regions)
        width, extra = divmod(max_length - min_length + 1, count)
        self.bins = []
        low = min_length
        for index in range(count):
            size = width + (index < extra)
            self.bins.append(_Bin(low, low + size - 1))
            low += size
        self._allowed_bins = _worker_bin_indices(len(self.bins), worker_id, wcount)
        self._next_bin = self._allowed_bins[0]
        self.current = None
        self.set_visit_limits(attempts_per_visit, accepted_per_visit)

    def set_visit_limits(self, attempts_per_visit, accepted_per_visit):
        """Apply new limits, including to a previously started visit."""
        if type(attempts_per_visit) is not int or attempts_per_visit < 1:
            raise ValueError('attempts_per_visit must be a positive integer')
        if type(accepted_per_visit) is not int or accepted_per_visit < 1:
            raise ValueError('accepted_per_visit must be a positive integer')
        self.attempts_per_visit = attempts_per_visit
        self.accepted_per_visit = accepted_per_visit
        if self.current is not None:
            self.current['done'] = (self.current['accepted'] >= accepted_per_visit or
                                    self.current['attempts'] >= attempts_per_visit)

    def next_length(self, remaining_designs, remaining_attempts=None):
        if remaining_designs < 1 or (remaining_attempts is not None and remaining_attempts < 1):
            raise ValueError("a visit needs at least one remaining design and attempt")
        if self.current is not None and not self.current['done']:
            return self.current['length']

        index = self._next_bin
        region = self.bins[index]
        self.current = dict(bin=index, length=region.next_length(), attempts=0,
                            successful=0, accepted=0, done=False)
        pos = self._allowed_bins.index(index)
        self._next_bin = self._allowed_bins[(pos + 1) % len(self._allowed_bins)]
        return self.current['length']

    def preview_lengths(self, limit=1, *, include_active=False):
        """Return upcoming *visits*, independent of attempts left at the active length.

        A success can shorten the current visit but cannot change the next bin.
        Simulate only on copies so neither claims nor checkpoint state change.
        """
        active = []
        if include_active and self.current and not self.current['done'] and limit > 0:
            active.append(self.current['length'])
        regions = [deepcopy(self.bins[i]) for i in self._allowed_bins]
        offset = self._allowed_bins.index(self._next_bin)
        return active + [regions[(offset + step) % len(regions)].next_length()
                         for step in range(limit - len(active))]

    def eviction_candidate(self, lengths):
        """Pick a resident design length, ordered oldest first, without advancing the schedule."""
        oldest = next(iter(lengths))
        horizon = 8
        # If the oldest entry cannot recur within the preview, it wins even
        # if other entries are absent too. Avoid simulating large bins then.
        for index in self._allowed_bins:
            region = self.bins[index]
            remaining = region.high - region.low + 1 - len(region.visited)
            if oldest in region.visited and remaining * len(self._allowed_bins) >= horizon:
                return oldest

        future = self.preview_lengths(horizon)
        # An absent entry ranks furthest. max() keeps the oldest on ties.
        return max(lengths, key=lambda n: future.index(n) if n in future else len(future))

    def record(self, accepted_outputs, *, recovering_legacy=False):
        """Record one attempted trajectory, including zero-output failures."""
        if (self.current is None or (self.current['done'] and not recovering_legacy) or
                type(accepted_outputs) is not int or accepted_outputs < 0):
            raise ValueError("no active visit or invalid accepted count")
        block = self.current
        region = self.bins[block['bin']]
        block['attempts'] += 1
        region.attempted += 1
        block['accepted'] += accepted_outputs
        region.accepted += accepted_outputs
        if accepted_outputs:
            block['successful'] += 1
            region.successful += 1
        block['done'] = (block['accepted'] >= self.accepted_per_visit or
                         block['attempts'] >= self.attempts_per_visit)

    def to_state(self):
        return {
            'bins': [dict(low=b.low, high=b.high, attempted=b.attempted,
                          successful=b.successful, accepted=b.accepted,
                          visited=sorted(b.visited)) for b in self.bins],
            'next_bin': self._next_bin,
            'current': None if self.current is None else dict(self.current),
        }

    @classmethod
    def from_state(cls, state, min_length, max_length, *, legacy=False,
                   fixed_v2=False, attempts_per_visit=DEFAULT_TRAJECTORY_REPEATS,
                   accepted_per_visit=DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS,
                   worker_id=None, worker_count=1, bin_count=None):
        """Validate saved state before it can affect scheduling."""
        def integer(value, minimum=0):
            if type(value) is not int or value < minimum:
                raise ValueError('invalid scheduler counter')
            return value

        integer(attempts_per_visit, 1)
        integer(accepted_per_visit, 1)
        if not isinstance(state, dict) or not isinstance(state.get('bins'), list):
            raise ValueError('invalid scheduler state')
        data = state['bins']
        if not 1 <= len(data) <= min(4, max_length - min_length + 1):
            raise ValueError('invalid region count')
        if bin_count is not None and len(data) != int(bin_count):
            raise ValueError('region count does not match coordinator topology')
        width, extra = divmod(max_length - min_length + 1, len(data))
        bins, low = [], min_length
        for index, entry in enumerate(data):
            if not isinstance(entry, dict):
                raise ValueError('invalid region')
            high = low + width + (index < extra) - 1
            if (type(entry.get('low')) is not int or type(entry.get('high')) is not int or
                    entry['low'] != low or entry['high'] != high):
                raise ValueError('region boundaries do not match the campaign')
            attempted = integer(entry.get('attempted'))
            successful = integer(entry.get('successful'))
            accepted = integer(entry.get('accepted'))
            visited = entry.get('visited')
            if (not isinstance(visited, list) or
                    any(type(n) is not int or n < low or n > high for n in visited) or
                    len(visited) != len(set(visited)) or
                    successful > attempted or successful > accepted or
                    bool(successful) != bool(accepted)):
                raise ValueError('invalid region history')
            bins.append(_Bin(low, high, attempted, successful, accepted, set(visited)))
            low = high + 1

        allowed_bins = _worker_bin_indices(len(bins), worker_id, worker_count)
        next_bin = integer(state.get('next_bin'))
        if next_bin not in allowed_bins:
            raise ValueError('invalid next region')
        current = state.get('current')
        if current is None:
            if next_bin != allowed_bins[0] or any(b.attempted or b.visited for b in bins):
                raise ValueError('missing current visit')
        else:
            if not isinstance(current, dict):
                raise ValueError('invalid visit')
            keys = {'bin', 'length', 'attempts', 'successful', 'accepted', 'done'}
            if legacy:
                keys |= {'target', 'limit'}
            if set(current) != keys or type(current['done']) is not bool:
                raise ValueError('invalid visit fields')
            index = integer(current['bin'])
            length = integer(current['length'], 1)
            attempts = integer(current['attempts'])
            successful = integer(current['successful'])
            accepted = integer(current['accepted'])
            if legacy:
                target = integer(current['target'], 1)
                limit = integer(current['limit'], 1)
                if limit > 8 or attempts > limit:
                    raise ValueError('invalid legacy attempt limit')
                expected_done = accepted >= target or attempts >= limit
            else:
                # Version-1 visits may have used six to eight attempts before
                # migration to version 2. Later versions can use any positive limit.
                if fixed_v2 and attempts > 8:
                    raise ValueError('invalid visit attempt count')
                expected_done = accepted >= accepted_per_visit or attempts >= attempts_per_visit
            if index not in allowed_bins:
                raise ValueError('invalid visit region')
            region = bins[index]
            expected_next = allowed_bins[(allowed_bins.index(index) + 1) % len(allowed_bins)]
            if (length not in region.visited or
                    successful > attempts or successful > accepted or
                    bool(successful) != bool(accepted) or
                    attempts > region.attempted or successful > region.successful or
                    accepted > region.accepted or next_bin != expected_next or
                    current['done'] != expected_done):
                raise ValueError('inconsistent visit history')
            current = {key: current[key] for key in ('bin', 'length', 'attempts', 'successful', 'accepted')}
            current['done'] = accepted >= accepted_per_visit or attempts >= attempts_per_visit
        result = cls.__new__(cls)
        result.bins, result._allowed_bins, result._next_bin, result.current = bins, allowed_bins, next_bin, current
        result.attempts_per_visit = attempts_per_visit
        result.accepted_per_visit = accepted_per_visit
        return result


def legacy_scheduling_identity(target_settings, advanced_settings, filters):
    """Pre-multi-GPU fingerprint matching HEAD verbatim for seamless checkpoint migration."""
    target = dict(target_settings)
    target.pop('design_path', None)
    pdb = target.get('starting_pdb')
    if isinstance(pdb, str):
        try:
            with open(os.path.expanduser(pdb), 'rb') as stream:
                target['starting_pdb_sha256'] = hashlib.sha256(stream.read()).hexdigest()
        except OSError:
            target['starting_pdb_sha256'] = None
    payload = json.dumps([target, advanced_settings, filters], sort_keys=True,
                         separators=(',', ':'), ensure_ascii=True)
    return hashlib.sha256(payload.encode('utf-8')).hexdigest()


def _scheduling_identity_with_excluded_keys(
    target_settings,
    advanced_settings,
    filters,
    *,
    excluded_advanced_keys,
    worker_id=None,
    worker_count=None,
    bin_count=None,
):
    target = dict(target_settings)
    target.pop('design_path', None)
    pdb = target.get('starting_pdb')
    if isinstance(pdb, str):
        # Use basename + content hash so moving the same PDB across host paths
        # (e.g. /root/software vs /home/ubuntu/software) preserves history.
        target['starting_pdb'] = os.path.basename(pdb)
        try:
            with open(os.path.expanduser(pdb), 'rb') as stream:
                target['starting_pdb_sha256'] = hashlib.sha256(stream.read()).hexdigest()
        except OSError:
            # The normal input checks still report an unusable target path.
            target['starting_pdb_sha256'] = None
    advanced = {k: v for k, v in dict(advanced_settings).items()
                if k not in excluded_advanced_keys}
    items = [target, advanced, filters]
    if worker_count is not None and int(worker_count) > 1:
        worker_meta = {'worker_id': int(worker_id), 'worker_count': int(worker_count)}
        if bin_count is not None:
            worker_meta['bin_count'] = int(bin_count)
        items.append(worker_meta)
    payload = json.dumps(items, sort_keys=True,
                         separators=(',', ':'), ensure_ascii=True)
    return hashlib.sha256(payload.encode('utf-8')).hexdigest()


def scheduling_identity(target_settings, advanced_settings, filters, *,
                        worker_id=None, worker_count=None, bin_count=None):
    """Fingerprint portable scientific settings and target contents that define a campaign."""
    return _scheduling_identity_with_excluded_keys(
        target_settings,
        advanced_settings,
        filters,
        excluded_advanced_keys=_OPERATIONAL_ADVANCED_KEYS,
        worker_id=worker_id,
        worker_count=worker_count,
        bin_count=bin_count,
    )


def legacy_scheduling_identities(target_settings, advanced_settings, filters, *,
                                 worker_id=None, worker_count=None, bin_count=None):
    """Return prior checkpoint identities accepted for seamless resume across presentation-flag changes."""
    current = scheduling_identity(
        target_settings, advanced_settings, filters,
        worker_id=worker_id, worker_count=worker_count, bin_count=bin_count,
    )
    base_adv = dict(advanced_settings)
    variants = [base_adv]
    for plots_val in (True, False):
        for anim_val in (True, False):
            v = dict(base_adv)
            v['save_design_trajectory_plots'] = plots_val
            v['save_design_animations'] = anim_val
            variants.append(v)

    is_single_worker = worker_count is None or int(worker_count) <= 1
    out = []
    seen = {current}
    for adv_variant in variants:
        pre_media_id = _scheduling_identity_with_excluded_keys(
            target_settings,
            adv_variant,
            filters,
            excluded_advanced_keys=_BASE_OPERATIONAL_ADVANCED_KEYS,
            worker_id=worker_id,
            worker_count=worker_count,
            bin_count=bin_count,
        )
        if pre_media_id not in seen:
            seen.add(pre_media_id)
            out.append(pre_media_id)
        if is_single_worker:
            old_id = legacy_scheduling_identity(target_settings, adv_variant, filters)
            if old_id not in seen:
                seen.add(old_id)
                out.append(old_id)
    return out


class TrajectoryScheduleCheckpoint:
    """Atomic scheduling history; accepted PDBs remain the source of truth."""

    VERSION = 4

    def __init__(self, path, identity, min_length, max_length,
                 remaining_designs, remaining_attempts, accepted_files,
                 attempts_per_visit=DEFAULT_TRAJECTORY_REPEATS,
                 accepted_per_visit=DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS,
                 *, shared_output=False, worker_id=None, worker_count=1,
                 bin_count=None, legacy_identities=None):
        if type(attempts_per_visit) is not int or attempts_per_visit < 1:
            raise ValueError('attempts_per_visit must be a positive integer')
        if type(accepted_per_visit) is not int or accepted_per_visit < 1:
            raise ValueError('accepted_per_visit must be a positive integer')
        self.path = Path(path)
        self.identity = identity
        self.shared_output = bool(shared_output)
        self.worker_id = worker_id
        self.worker_count = 1 if worker_count is None else int(worker_count)
        self.bin_count = bin_count
        self.accepted = self._accepted_names(accepted_files)
        self.inflight = None
        self.scheduler = None
        accepted_legacy = set(legacy_identities or ())
        try:
            with self.path.open(encoding='utf-8') as stream:
                state = json.load(stream)
        except FileNotFoundError:
            state = None
        except (ValueError, UnicodeError):
            state = None
            warnings.warn('Invalid trajectory scheduling state; starting fresh history.', RuntimeWarning)
        if state is not None:
            try:
                if not isinstance(state, dict) or state.get('version') not in (1, 2, 3, self.VERSION):
                    raise ValueError('unknown checkpoint version')
                legacy = state['version'] == 1
                saved_limit = (state.get('attempts_per_visit') if state['version'] >= 3
                               else DEFAULT_TRAJECTORY_REPEATS)
                saved_target = (state.get('accepted_per_visit') if state['version'] == self.VERSION
                                else DEFAULT_TRAJECTORY_ACCEPTED_DESIGNS)
                if type(saved_limit) is not int or saved_limit < 1:
                    raise ValueError('invalid saved trajectory repeat limit')
                if type(saved_target) is not int or saved_target < 1:
                    raise ValueError('invalid saved accepted-design target')
                saved_identity = state.get('identity')
                migrated_identity = False
                if saved_identity != identity:
                    if saved_identity in accepted_legacy:
                        migrated_identity = True
                    else:
                        raise ValueError('campaign settings changed')
                saved_accepted = self._accepted_names(state['accepted_files'])
                scheduler = TrajectoryLengthScheduler.from_state(state['scheduler'], min_length, max_length,
                    legacy=legacy, fixed_v2=state['version'] == 2, attempts_per_visit=saved_limit,
                    accepted_per_visit=saved_target,
                    worker_id=self.worker_id, worker_count=self.worker_count,
                    bin_count=self.bin_count)
                if sum(b.accepted for b in scheduler.bins) > len(saved_accepted):
                    raise ValueError('accepted history exceeds saved files')
                inflight = state.get('inflight')
                if inflight is None:
                    if self.shared_output:
                        if saved_accepted - self.accepted:
                            raise ValueError('accepted files changed outside the checkpoint')
                    elif saved_accepted != self.accepted:
                        raise ValueError('accepted files changed outside the checkpoint')
                else:
                    saved_current = state['scheduler'].get('current')
                    if (scheduler.current is None or saved_current['done'] or
                            not self._valid_attempt_name(inflight, scheduler.current['length'])):
                        raise ValueError('invalid in-flight attempt')
                    # A crash can happen before or after accepted files are copied.
                    # Count only new files attributable to this one trajectory.
                    added = self._added_for_attempt(
                        saved_accepted, self.accepted, inflight,
                        allow_external_additions=self.shared_output,
                    )
                    scheduler.record(len(added), recovering_legacy=legacy)
                changed_limit = saved_limit != attempts_per_visit
                changed_target = saved_target != accepted_per_visit
                scheduler.set_visit_limits(attempts_per_visit, accepted_per_visit)
                self.scheduler = scheduler
                if (inflight is not None or state['version'] != self.VERSION or
                        changed_limit or changed_target or migrated_identity):
                    self._save()  # Commit recovery/migration before a new attempt.
                if inflight is not None:
                    warnings.warn('Recovered an interrupted trajectory as a completed attempt.', RuntimeWarning)
                if legacy:
                    label = 'five' if attempts_per_visit == 5 else str(attempts_per_visit)
                    warnings.warn(f'Migrated trajectory scheduling state to the {label}-attempt policy.', RuntimeWarning)
                else:
                    if changed_limit:
                        warnings.warn(f'Trajectory repeat limit changed from {saved_limit} to {attempts_per_visit}; '
                                      'the current visit uses the new limit.', RuntimeWarning)
                    if changed_target:
                        warnings.warn(f'Trajectory accepted-design target changed from {saved_target} to '
                                      f'{accepted_per_visit}; the current visit uses the new target.', RuntimeWarning)
            except (ValueError, TypeError, KeyError) as error:
                warnings.warn(f'Cannot reuse trajectory scheduling state ({error}); starting fresh history.', RuntimeWarning)
        if self.scheduler is None:
            self.scheduler = TrajectoryLengthScheduler(min_length, max_length,
                remaining_designs, remaining_attempts, attempts_per_visit=attempts_per_visit,
                accepted_per_visit=accepted_per_visit,
                worker_id=self.worker_id, worker_count=self.worker_count,
                bin_count=self.bin_count)

    @staticmethod
    def _accepted_names(files):
        if not isinstance(files, (list, tuple, set, frozenset)):
            raise ValueError('invalid accepted-file snapshot')
        if any(not isinstance(name, str) or Path(name).name != name or
               not name.endswith('.pdb') or name.startswith('.') for name in files):
            raise ValueError('invalid accepted-file name')
        if len(files) != len(set(files)):
            raise ValueError('duplicate accepted-file name')
        return set(files)

    @staticmethod
    def _added_for_attempt(before, after, name, *, allow_external_additions=False):
        if before - after:
            raise ValueError('accepted files changed outside the current attempt')
        added = after - before
        pattern = re.compile(re.escape(name) + r'_mpnn\d+_model\d+\.pdb')
        if allow_external_additions:
            return {item for item in added if pattern.fullmatch(item) is not None}
        if any(pattern.fullmatch(item) is None for item in added):
            raise ValueError('accepted files changed outside the current attempt')
        return added

    @staticmethod
    def _valid_attempt_name(name, length):
        if not isinstance(name, str) or Path(name).name != name:
            return False
        match = re.fullmatch(r'.*_l(\d+)_s(\d+)', name)
        return match is not None and int(match.group(1)) == length

    def _save(self):
        state = {'version': self.VERSION, 'identity': self.identity,
                 'attempts_per_visit': self.scheduler.attempts_per_visit,
                 'accepted_per_visit': self.scheduler.accepted_per_visit,
                 'accepted_files': sorted(self.accepted), 'inflight': self.inflight,
                 'scheduler': self.scheduler.to_state()}
        # The temporary file lives beside the checkpoint, so replace is atomic.
        name = None
        try:
            with tempfile.NamedTemporaryFile(mode='w', encoding='utf-8', dir=self.path.parent,
                                             prefix='.trajectory-schedule-', delete=False) as stream:
                name = stream.name
                json.dump(state, stream, sort_keys=True, separators=(',', ':'))
                stream.write('\n')
                stream.flush()
                os.fsync(stream.fileno())
            os.replace(name, self.path)
        finally:
            if name is not None and os.path.exists(name):
                os.unlink(name)

    def begin_attempt(self, name, accepted_files):
        """Persist the selected visit before running a trajectory."""
        if self.inflight is not None or self.scheduler.current is None or self.scheduler.current['done']:
            raise ValueError('no active visit for a new attempt')
        if not self._valid_attempt_name(name, self.scheduler.current['length']):
            raise ValueError('invalid trajectory name')
        actual = self._accepted_names(accepted_files)
        if self.shared_output:
            if self.accepted - actual:
                return False
            self.accepted = actual
        elif actual != self.accepted:
            return False
        self.inflight = name
        self._save()
        return True

    def finish_attempt(self, accepted_files):
        """Commit one attempt, or discard history if external files changed."""
        if self.inflight is None:
            raise ValueError('no in-flight attempt')
        actual = self._accepted_names(accepted_files)
        try:
            added = self._added_for_attempt(
                self.accepted, actual, self.inflight,
                allow_external_additions=self.shared_output,
            )
        except ValueError as error:
            warnings.warn(f'{error}; starting fresh trajectory scheduling history.', RuntimeWarning)
            return False
        self.scheduler.record(len(added))
        self.accepted, self.inflight = actual, None
        self._save()
        return True
