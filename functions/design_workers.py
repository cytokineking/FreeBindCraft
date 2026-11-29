"""Multi-GPU campaign planning, supervision, and single-owner finalization.

Follows BindCraft2's multi-GPU setting nomenclature:
  - auto_multi_gpu / --auto-multi-gpu / --no-auto-multi-gpu / BINDCRAFT_AUTO_MULTI_GPU
  - gpu_ids / --gpu-ids / BINDCRAFT_GPU_IDS
  - design_workers / --design-workers / BINDCRAFT_DESIGN_WORKERS
  - workers_per_gpu / --workers-per-gpu / BINDCRAFT_WORKERS_PER_GPU
  - max_workers_per_gpu / --max-workers-per-gpu / BINDCRAFT_MAX_WORKERS_PER_GPU
  - worker_launch_stagger / --worker-launch-stagger / BINDCRAFT_WORKER_LAUNCH_STAGGER

Pure Python standard library only so the coordinator never imports JAX/PyTorch
and never calls ``cuInit`` in the parent process before pinning GPUs.
"""
from __future__ import annotations

import json
import math
import os
from pathlib import Path
import signal
import subprocess
import sys
import threading
import time
import warnings


DESIGN_ACTIVATION_BYTES_PER_RESIDUE_PAIR = 38000
DESIGN_MODEL_RESIDENT_GB = 5.5
DESIGN_MEMORY_SAFETY_FACTOR = 2.0
GPU_MEMORY_HEADROOM_GB = 4.0
TMOL_WORKER_VRAM_GB = 1.5
MAXIMUM_WORKERS_PER_GPU = 8
AUTOMATIC_WORKERS_PER_GPU = 7
DEFAULT_WORKERS_PER_GPU = 1
HOST_MEMORY_PER_WORKER_GB = 6.0
TMOL_HOST_MEMORY_PER_WORKER_GB = 8.0
PACKED_LAUNCH_STAGGER_SECONDS = 0.0

XLA_MEMORY_ENV_VARS = (
    "XLA_PYTHON_CLIENT_MEM_FRACTION",
    "XLA_CLIENT_MEM_FRACTION",
    "XLA_PYTHON_CLIENT_PREALLOCATE",
    "XLA_CLIENT_PREALLOCATE",
)

_CUDA_DISCOVERY_SNIPPET = """
import ctypes, json, sys
try:
    driver = ctypes.CDLL("libcuda.so.1")
    if driver.cuInit(0) != 0:
        sys.exit(1)
    count = ctypes.c_int()
    if driver.cuDeviceGetCount(ctypes.byref(count)) != 0:
        sys.exit(1)
    uuids = []
    for ordinal in range(count.value):
        dev = ctypes.c_int()
        blob = (ctypes.c_char * 16)()
        if driver.cuDeviceGet(ctypes.byref(dev), ordinal) != 0 or driver.cuDeviceGetUuid(blob, dev) != 0:
            sys.exit(1)
        h = blob.raw.hex()
        uuids.append("GPU-" + "-".join((h[:8], h[8:12], h[12:16], h[16:20], h[20:])))
    print(json.dumps(uuids))
except Exception:
    sys.exit(1)
"""


def has_explicit_xla_memory_env(environ: dict | None = None) -> bool:
    env = os.environ if environ is None else environ
    return any(key in env for key in XLA_MEMORY_ENV_VARS)


def running_as_design_worker() -> bool:
    return "BINDCRAFT_WORKER_ID" in os.environ


def coordinator_pid_alive() -> bool:
    raw = (os.environ.get("BINDCRAFT_COORDINATOR_PID") or "").strip()
    if not raw.isdigit() or int(raw) <= 0:
        return False
    try:
        os.kill(int(raw), 0)
        return True
    except PermissionError:
        return True
    except OSError:
        return False


def validate_managed_worker_env(campaign_state) -> tuple[int, int, str]:
    """Validate that ``BINDCRAFT_WORKER_ID`` belongs to a live coordinator invocation."""
    raw_id = (os.environ.get("BINDCRAFT_WORKER_ID") or "").strip()
    raw_count = (os.environ.get("BINDCRAFT_WORKER_COUNT") or "1").strip()
    inv_id = (os.environ.get("BINDCRAFT_INVOCATION_ID") or "").strip()

    wcount = int(raw_count) if (raw_count.isdigit() and int(raw_count) >= 1) else 0
    wid = int(raw_id) if raw_id.isdigit() else -1
    if wid < 0 or wcount < 1 or wid >= wcount:
        raise RuntimeError(
            f"Invalid BINDCRAFT_WORKER_ID={raw_id!r} for BINDCRAFT_WORKER_COUNT={raw_count!r}"
        )
    if not coordinator_pid_alive():
        raise RuntimeError(
            "BINDCRAFT_WORKER_ID is set without a live BINDCRAFT_COORDINATOR_PID; "
            "unset BINDCRAFT_WORKER_* environment variables before launching a standalone run."
        )
    if not inv_id:
        raise RuntimeError(
            "BINDCRAFT_WORKER_ID is set without BINDCRAFT_INVOCATION_ID; "
            "unset BINDCRAFT_WORKER_* environment variables before launching a standalone run."
        )
    state = campaign_state.read()
    if state.get("invocation_id") != inv_id or state.get("status") != "running":
        raise RuntimeError(
            "BINDCRAFT_WORKER_ID does not match an active running campaign invocation "
            f"(expected {inv_id!r}, found invocation={state.get('invocation_id')!r}, "
            f"status={state.get('status')!r})."
        )
    return wid, wcount, inv_id


def _parse_bool(value, name: str) -> bool:
    if isinstance(value, bool):
        return value
    if isinstance(value, str):
        norm = value.strip().lower()
        if norm in {"1", "true", "yes", "on"}:
            return True
        if norm in {"0", "false", "no", "off"}:
            return False
    raise ValueError(f"{name} must be a boolean (true/false), got {value!r}")


def _parse_positive_int(value, name: str) -> int:
    if isinstance(value, (bool, float)):
        raise ValueError(f"{name} must be a positive integer, got {value!r}")
    try:
        parsed = int(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a positive integer, got {value!r}") from exc
    if parsed < 1:
        raise ValueError(f"{name} must be a positive integer, got {value!r}")
    return parsed


def _parse_workers_per_gpu(value, _name: str = "workers_per_gpu") -> int | str:
    if isinstance(value, str) and value.strip().lower() == "auto":
        return "auto"
    return _parse_positive_int(value, "workers_per_gpu")


def _parse_nonnegative_float(value, name: str) -> float:
    if isinstance(value, bool):
        raise ValueError(f"{name} must be a finite non-negative number, got {value!r}")
    try:
        parsed = float(value)
    except (TypeError, ValueError) as exc:
        raise ValueError(f"{name} must be a finite non-negative number, got {value!r}") from exc
    if not math.isfinite(parsed) or parsed < 0.0:
        raise ValueError(f"{name} must be a finite non-negative number, got {value!r}")
    return parsed


def _pick_setting(args, settings: dict, key: str, env_name: str, default, parser=None, *, preserve_empty_cli: bool = False):
    cli_val = getattr(args, key, None)
    if cli_val is not None:
        return parser(cli_val, f"--{key.replace('_', '-')}") if parser else cli_val
    env_val = os.environ.get(env_name)
    if env_val not in (None, ""):
        return parser(env_val, env_name) if parser else env_val
    if key in settings and settings[key] is not None and (preserve_empty_cli or settings[key] != ""):
        return parser(settings[key], key) if parser else settings[key]
    return default


def resolve_multi_gpu_config(args, advanced_settings: dict) -> dict:
    """Resolve BindCraft2-named multi-GPU controls (CLI > env > JSON > default)."""
    settings = advanced_settings or {}
    return {
        "auto_multi_gpu": _pick_setting(args, settings, "auto_multi_gpu", "BINDCRAFT_AUTO_MULTI_GPU", True, _parse_bool),
        "gpu_ids": _pick_setting(args, settings, "gpu_ids", "BINDCRAFT_GPU_IDS", None, preserve_empty_cli=True),
        "design_workers": _pick_setting(args, settings, "design_workers", "BINDCRAFT_DESIGN_WORKERS", None, _parse_positive_int),
        "workers_per_gpu": _pick_setting(args, settings, "workers_per_gpu", "BINDCRAFT_WORKERS_PER_GPU", DEFAULT_WORKERS_PER_GPU, _parse_workers_per_gpu),
        "max_workers_per_gpu": _pick_setting(args, settings, "max_workers_per_gpu", "BINDCRAFT_MAX_WORKERS_PER_GPU", MAXIMUM_WORKERS_PER_GPU, _parse_positive_int),
        "worker_launch_stagger": _pick_setting(args, settings, "worker_launch_stagger", "BINDCRAFT_WORKER_LAUNCH_STAGGER", PACKED_LAUNCH_STAGGER_SECONDS, _parse_nonnegative_float),
    }


def _metal_active() -> bool:
    return os.environ.get("JAX_PLATFORMS", "").strip().lower() == "metal" or sys.platform == "darwin"


def _discover_cuda_uuids_via_subprocess() -> list[str] | None:
    """Discover visible CUDA UUIDs in a helper process so the parent never calls cuInit()."""
    try:
        result = subprocess.run(
            [sys.executable, "-c", _CUDA_DISCOVERY_SNIPPET],
            capture_output=True, text=True, timeout=15.0, check=False,
        )
        if result.returncode == 0 and result.stdout.strip():
            parsed = json.loads(result.stdout.strip())
            if isinstance(parsed, list):
                return [str(item) for item in parsed]
    except (OSError, subprocess.SubprocessError, ValueError):
        pass
    return None


def visible_design_gpus() -> list[str]:
    """Return visible CUDA GPU identifiers without initializing CUDA in this process."""
    if _metal_active():
        return []
    discovered = _discover_cuda_uuids_via_subprocess()
    if discovered is not None:
        return discovered
    env_visible = os.environ.get("CUDA_VISIBLE_DEVICES")
    if env_visible is not None:
        raw = [item.strip() for item in env_visible.split(",") if item.strip()]
        return [] if (not raw or raw in (["-1"], ["NoDevFiles"])) else raw
    try:
        listing = subprocess.run(
            ["nvidia-smi", "--query-gpu=uuid", "--format=csv,noheader"],
            capture_output=True, text=True, timeout=10.0, check=True,
        ).stdout
        return [line.strip() for line in listing.splitlines() if line.strip()]
    except (OSError, subprocess.SubprocessError):
        return []


def selected_design_gpus(gpu_ids: str | int | list | tuple | None = None) -> list[str]:
    gpus = visible_design_gpus()
    if gpu_ids is None:
        return gpus
    if isinstance(gpu_ids, str):
        norm = gpu_ids.strip()
        if norm.lower() == "all":
            return gpus
        if not norm:
            raise ValueError("gpu_ids must specify at least one GPU index, UUID, or 'all'")
        named = norm.split(",")
    elif isinstance(gpu_ids, (list, tuple)):
        if not gpu_ids:
            raise ValueError("gpu_ids must specify at least one GPU index, UUID, or 'all'")
        named = list(gpu_ids)
    elif isinstance(gpu_ids, bool):
        raise ValueError(f"gpu_ids must be a GPU index, UUID, list, or 'all', got {gpu_ids!r}")
    else:
        named = [gpu_ids]

    # Map literal device IDs first, then visible ordinals 0..N-1 so fallback masks
    # like CUDA_VISIBLE_DEVICES=1,0 resolve ordinal "0" to physical card "1".
    aliases = {gpu: gpu for gpu in gpus}
    for ordinal, gpu in enumerate(gpus):
        aliases[str(ordinal)] = gpu
    requested = [str(device).strip() for device in named if str(device).strip()]
    if not requested:
        raise ValueError("gpu_ids must specify at least one GPU index, UUID, or 'all'")
    missing = [device for device in requested if device not in aliases]
    if missing:
        raise ValueError(f"requested GPUs {missing} are not visible to this process")
    return list(dict.fromkeys(aliases[device] for device in requested))


def design_gpu_memory_gb() -> dict[str, tuple[float, float]]:
    try:
        listing = subprocess.run(
            ["nvidia-smi", "--query-gpu=uuid,memory.free,memory.total", "--format=csv,noheader,nounits"],
            capture_output=True, text=True, timeout=10.0, check=True,
        ).stdout
    except (OSError, subprocess.SubprocessError):
        return {}
    memory: dict[str, tuple[float, float]] = {}
    for line in listing.splitlines():
        fields = [f.strip() for f in line.split(",")]
        if len(fields) == 3:
            try:
                memory[fields[0]] = (float(fields[1]) / 1024.0, float(fields[2]) / 1024.0)
            except ValueError:
                continue
    return memory


def estimate_target_residue_count(starting_pdb: str | None, chains: str | None) -> int:
    if not starting_pdb:
        return 0
    pdb_path = Path(os.path.expanduser(starting_pdb))
    if not pdb_path.is_file():
        return 0
    chain_filter = {c.strip() for c in str(chains).split(",") if c.strip()} if chains else None
    residues: set[tuple[str, str, str]] = set()
    try:
        with pdb_path.open("r", encoding="utf-8", errors="ignore") as stream:
            for line in stream:
                if line.startswith("ATOM  ") and len(line) >= 27:
                    cid = line[21].strip()
                    if not chain_filter or cid in chain_filter:
                        residues.add((cid, line[22:26].strip(), line[26].strip()))
    except OSError:
        return 0
    return len(residues)


def estimate_design_memory_gb(residue_count: int, backend: str | None = None) -> float:
    base = DESIGN_MEMORY_SAFETY_FACTOR * (
        DESIGN_MODEL_RESIDENT_GB
        + DESIGN_ACTIVATION_BYTES_PER_RESIDUE_PAIR * (int(residue_count) ** 2) / 1e9
    )
    return base + (TMOL_WORKER_VRAM_GB if backend == "tmol" else 0.0)


def design_worker_memory_fractions(
    free_gb: float, total_gb: float, worker_count: int, backend: str | None = None,
) -> list[float]:
    if not total_gb or worker_count < 2:
        return [0.0] * worker_count
    tmol_reserve = TMOL_WORKER_VRAM_GB * worker_count if backend == "tmol" else 0.0
    usable = max(0.0, free_gb - GPU_MEMORY_HEADROOM_GB - tmol_reserve)
    fraction = round(min(0.85, max(0.10, (usable / worker_count) / total_gb)), 3)
    return [fraction] * worker_count


def _cgroup_available_memory_gb() -> float | None:
    for limit_p, usage_p in (
        (Path("/sys/fs/cgroup/memory.max"), Path("/sys/fs/cgroup/memory.current")),
        (Path("/sys/fs/cgroup/memory/memory.limit_in_bytes"), Path("/sys/fs/cgroup/memory/memory.usage_in_bytes")),
    ):
        try:
            raw_limit = limit_p.read_text(encoding="utf-8").strip()
            if raw_limit and raw_limit != "max":
                limit_b, usage_b = int(raw_limit), int(usage_p.read_text(encoding="utf-8").strip())
                if 0 < limit_b < (1 << 60):
                    return max(0.0, (limit_b - usage_b) / (1024.0 ** 3))
        except (OSError, ValueError):
            continue
    return None


def available_host_memory_gb() -> float | None:
    host_gb: float | None = None
    try:
        with open("/proc/meminfo", encoding="utf-8") as stream:
            for line in stream:
                if line.startswith("MemAvailable:"):
                    host_gb = int(line.split()[1]) / (1024.0 ** 2)
                    break
    except OSError:
        pass
    cgroup_gb = _cgroup_available_memory_gb()
    if cgroup_gb is not None:
        return min(host_gb, cgroup_gb) if host_gb is not None else cgroup_gb
    return host_gb


def host_memory_worker_ceiling(gpu_count: int, backend: str | None = None) -> int:
    available_gb = available_host_memory_gb()
    if available_gb is None or gpu_count < 1:
        return MAXIMUM_WORKERS_PER_GPU
    per_worker_gb = TMOL_HOST_MEMORY_PER_WORKER_GB if backend == "tmol" else HOST_MEMORY_PER_WORKER_GB
    return max(1, int(available_gb // per_worker_gb) // gpu_count)


def design_workers_per_gpu(
    config: dict, free_gb: float, residue_count: int | None, backend: str | None = None,
    *, total_gb: float | None = None,
) -> int:
    requested = config["workers_per_gpu"]
    ceiling = max(1, int(config["max_workers_per_gpu"]))
    if requested == 1:
        return 1
    has_telemetry = free_gb > 0 and (total_gb is None or total_gb > 0)
    if requested == "auto":
        if residue_count and has_telemetry:
            per_worker = estimate_design_memory_gb(residue_count, backend=backend)
            workers = min(AUTOMATIC_WORKERS_PER_GPU, int(max(0.0, free_gb - GPU_MEMORY_HEADROOM_GB) // per_worker))
        else:
            workers = 1
    else:
        workers = int(requested)
        if workers > 1 and not has_telemetry:
            warnings.warn(
                "GPU VRAM telemetry unavailable; capping packed workers to 1 per GPU to prevent OOM.",
                RuntimeWarning,
            )
            workers = 1
        elif workers > 1 and residue_count:
            per_worker = estimate_design_memory_gb(residue_count, backend=backend)
            workers = min(workers, max(1, int(max(0.0, free_gb - GPU_MEMORY_HEADROOM_GB) // per_worker)))
    return max(1, min(ceiling, workers))


def plan_design_workers(
    config: dict,
    *,
    residue_count: int | None = None,
    trajectory_budget: int | None = None,
    backend: str | None = None,
    return_unbounded_count: bool = False,
):
    """Build the concrete worker-to-GPU plan in one pass."""
    gpus = selected_design_gpus(config.get("gpu_ids"))
    if not gpus:
        return ([], 0) if return_unbounded_count else []

    packing = config["workers_per_gpu"] != 1
    gpu_memory = design_gpu_memory_gb() if packing else {}
    host_ceiling = host_memory_worker_ceiling(len(gpus), backend=backend) if packing else 1

    per_card: list[int] = []
    for gpu in gpus:
        if not packing:
            per_card.append(1)
        else:
            free_gb, total_gb = gpu_memory.get(gpu, (0.0, 0.0))
            per_card.append(min(
                host_ceiling,
                design_workers_per_gpu(config, free_gb, residue_count, backend=backend, total_gb=total_gb),
            ))

    # Already ordered by rung (0..max_rung-1), round-robin across physical cards.
    plan: list[dict] = []
    for rung in range(max(per_card, default=0)):
        for card, gpu in enumerate(gpus):
            if rung < per_card[card]:
                plan.append({"gpu": gpu, "card": card, "rung": rung, "memory_fraction": 0.0})

    if config.get("design_workers") is not None:
        plan = plan[: int(config["design_workers"])]
    unbounded_count = len(plan)
    if trajectory_budget is not None and trajectory_budget > 0:
        plan = plan[: int(trajectory_budget)]

    if packing:
        for gpu in dict.fromkeys(w["gpu"] for w in plan):
            packed = [w for w in plan if w["gpu"] == gpu]
            free_gb, total_gb = gpu_memory.get(gpu, (0.0, 0.0))
            for worker, frac in zip(packed, design_worker_memory_fractions(free_gb, total_gb, len(packed), backend=backend)):
                worker["memory_fraction"] = frac

    return (plan, unbounded_count) if return_unbounded_count else plan


def compute_scheduler_bin_count(min_length: int, max_length: int, target_designs: int, worker_count: int) -> int:
    span = max(1, int(max_length) - int(min_length) + 1)
    return min(4, span, max(1, int(target_designs), int(worker_count)))


def worker_stop_reason(exit_code: int) -> str:
    if exit_code >= 0:
        return f"exited {exit_code}"
    try:
        return f"killed by {signal.Signals(-exit_code).name}"
    except ValueError:
        return f"killed by signal {-exit_code}"


def campaign_exit_status(exit_codes: list[int]) -> int:
    failure = next((code for code in exit_codes if code), 0)
    return 128 - failure if failure < 0 else failure


def _relay_worker_stream(stream, log_file, console_lock: threading.Lock, prefix: str) -> None:
    try:
        for line in stream:
            log_file.write(line)
            with console_lock:
                sys.stdout.write(f"{prefix}{line}")
                sys.stdout.flush()
    finally:
        try:
            stream.close()
        except OSError:
            pass


def _pgid_alive(pgid: int) -> bool:
    try:
        os.killpg(pgid, 0)
        return True
    except PermissionError:
        return True
    except OSError:
        return False


def _terminate_process_groups(procs: list[subprocess.Popen], grace_seconds: float = 10.0) -> None:
    """Send SIGTERM to every worker group, wait once against a shared deadline, then SIGKILL survivors."""
    if not procs:
        return
    pgids = [p.pid for p in procs]
    for pgid in pgids:
        try:
            os.killpg(pgid, signal.SIGTERM)
        except OSError:
            pass

    deadline = time.monotonic() + max(0.0, float(grace_seconds))
    while time.monotonic() < deadline:
        if all(p.poll() is not None and not _pgid_alive(p.pid) for p in procs):
            return
        time.sleep(0.05)

    for p in procs:
        if _pgid_alive(p.pid):
            try:
                os.killpg(p.pid, signal.SIGKILL)
            except OSError:
                pass
        if p.poll() is None:
            try:
                p.kill()
            except OSError:
                pass
            try:
                p.wait(timeout=2.0)
            except subprocess.TimeoutExpired:
                pass


def _terminate_process_group(proc: subprocess.Popen, grace_seconds: float = 10.0) -> None:
    _terminate_process_groups([proc], grace_seconds=grace_seconds)


def launch_design_workers(
    plan: list[dict],
    *,
    worker_command: list[str],
    log_directory: str,
    launch_stagger_seconds: float,
    campaign_state,
    design_paths: dict[str, str],
    finalize_campaign_fn,
    invocation_id: str | None = None,
    owner_lock_fd: int | None = None,
    terminate_grace_seconds: float = 10.0,
) -> int:
    """Spawn, supervise, and finalize a multi-GPU FreeBindCraft worker pool."""
    os.makedirs(log_directory, exist_ok=True)
    processes: list[tuple[int, dict, subprocess.Popen, str]] = []
    log_files = []
    relays: list[threading.Thread] = []
    console_lock = threading.Lock()
    stop_event = threading.Event()
    interrupted = {"signal": None}

    def _is_cancelled() -> bool:
        return stop_event.is_set() or interrupted["signal"] is not None

    # Lock-free signal handler: only records the signal and wakes the supervisor loop.
    def _handle_signal(signum, _frame):
        if interrupted["signal"] is None:
            interrupted["signal"] = signum
        stop_event.set()

    prev_sigint = signal.getsignal(signal.SIGINT)
    prev_sigterm = signal.getsignal(signal.SIGTERM)
    is_main = threading.current_thread() is threading.main_thread()
    if is_main:
        signal.signal(signal.SIGINT, _handle_signal)
        signal.signal(signal.SIGTERM, _handle_signal)

    explicit_xla_mem = has_explicit_xla_memory_env()
    pass_fds: tuple[int, ...] = ()
    if owner_lock_fd is not None:
        os.set_inheritable(owner_lock_fd, True)
        pass_fds = (owner_lock_fd,)

    try:
        launched_rung = 0
        for worker_index, worker in enumerate(plan):
            if _is_cancelled():
                break
            rung = int(worker.get("rung", 0))
            if rung != launched_rung and launch_stagger_seconds > 0:
                if stop_event.wait(timeout=launch_stagger_seconds):
                    break
            if _is_cancelled():
                break
            launched_rung = rung

            env = {
                **os.environ,
                "CUDA_VISIBLE_DEVICES": str(worker["gpu"]),
                "BINDCRAFT_WORKER_ID": str(worker_index),
                "BINDCRAFT_WORKER_COUNT": str(len(plan)),
                "BINDCRAFT_WORKER_GPU": str(worker["card"]),
                "BINDCRAFT_COORDINATOR_PID": str(os.getpid()),
            }
            if invocation_id:
                env["BINDCRAFT_INVOCATION_ID"] = str(invocation_id)
            if worker.get("memory_fraction") and not explicit_xla_mem:
                env["XLA_PYTHON_CLIENT_MEM_FRACTION"] = str(worker["memory_fraction"])

            log_path = os.path.join(log_directory, f"{os.getpid()}_worker_{worker_index:02d}_gpu_{worker['card']}.log")
            log_file = open(log_path, "a", encoding="utf-8", buffering=1)
            log_files.append(log_file)

            proc = subprocess.Popen(
                worker_command,
                env=env,
                stdout=subprocess.PIPE,
                stderr=subprocess.STDOUT,
                text=True,
                bufsize=1,
                start_new_session=True,
                pass_fds=pass_fds,
            )
            processes.append((worker_index, worker, proc, log_path))
            relay = threading.Thread(
                target=_relay_worker_stream,
                args=(proc.stdout, log_file, console_lock, f"[worker {worker_index} | gpu {worker['card']}] "),
                daemon=True,
            )
            relay.start()
            relays.append(relay)
            with console_lock:
                print(f"worker={worker_index} gpu={worker['card']} ({worker['gpu']}) log={log_path}", flush=True)

        finished_codes: dict[int, int] = {}
        abort_signalled = False
        while len(finished_codes) < len(processes):
            if _is_cancelled():
                _terminate_process_groups([p for _, _, p, _ in processes], grace_seconds=terminate_grace_seconds)
                for worker_index, worker, proc, log_path in processes:
                    if worker_index not in finished_codes:
                        code = proc.poll()
                        finished_codes[worker_index] = (
                            -int(interrupted["signal"] or signal.SIGTERM) if code is None else code
                        )
                        campaign_state.record_worker_exit(
                            worker_index, finished_codes[worker_index],
                            gpu=worker["card"], gpu_uuid=str(worker["gpu"]), log_path=log_path,
                            expected_invocation_id=invocation_id,
                        )
                break

            any_exited = False
            for worker_index, worker, proc, log_path in processes:
                if worker_index in finished_codes:
                    continue
                code = proc.poll()
                if code is None:
                    continue
                any_exited = True
                finished_codes[worker_index] = code
                campaign_state.record_worker_exit(
                    worker_index, code,
                    gpu=worker["card"], gpu_uuid=str(worker["gpu"]), log_path=log_path,
                    expected_invocation_id=invocation_id,
                )
                if code != 0:
                    with console_lock:
                        print(
                            f"campaign lost design worker {worker_index} (gpu {worker['card']}), "
                            f"{worker_stop_reason(code)} | {log_path}",
                            flush=True,
                        )
                    if not abort_signalled:
                        abort_signalled = True
                        campaign_state.request_stop("worker_failed", expected_invocation_id=invocation_id)

            if len(finished_codes) < len(processes) and not any_exited:
                stop_event.wait(timeout=0.1)

        _terminate_process_groups([p for _, _, p, _ in processes], grace_seconds=min(3.0, terminate_grace_seconds))
        for relay in relays:
            relay.join(timeout=5.0)

        exit_codes = [finished_codes[idx] for idx, _, _, _ in processes]
        if _is_cancelled():
            raise InterruptedError("Coordinator interrupted")

        lost = sum(1 for code in exit_codes if code != 0)
        if lost:
            print(
                f"campaign closed {lost} of {len(exit_codes)} design worker(s) short: "
                "refusing finalization until recovery succeeds; inspect worker logs above",
                flush=True,
            )
            campaign_state.mark_failed(
                stop_reason="worker_failed", workers_failed=lost,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            return campaign_exit_status(exit_codes)

        rc, _ = finalize_campaign_fn(check_cancelled=_is_cancelled)
        return int(rc)
    except InterruptedError:
        campaign_state.mark_failed(
            stop_reason="interrupted",
            workers_failed=sum(1 for _, _, p, _ in processes if (p.poll() or 0) != 0),
            design_paths=design_paths,
            expected_invocation_id=invocation_id,
        )
        return 128 + int(interrupted["signal"] or signal.SIGTERM)
    except BaseException as exc:
        if _is_cancelled():
            campaign_state.mark_failed(
                stop_reason="interrupted", workers_failed=0,
                design_paths=design_paths, expected_invocation_id=invocation_id,
            )
            return 128 + int(interrupted["signal"] or signal.SIGTERM)
        if not isinstance(exc, SystemExit):
            try:
                campaign_state.mark_failed(
                    stop_reason="error", workers_failed=max(1, len(plan)),
                    design_paths=design_paths, expected_invocation_id=invocation_id,
                )
            except Exception:
                pass
        raise
    finally:
        _terminate_process_groups([p for _, _, p, _ in processes], grace_seconds=terminate_grace_seconds)
        if is_main:
            signal.signal(signal.SIGINT, prev_sigint)
            signal.signal(signal.SIGTERM, prev_sigterm)
        for log_file in log_files:
            try:
                log_file.close()
            except OSError:
                pass
