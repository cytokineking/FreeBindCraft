# Copyright (c) 2026 Ariax Bio, LLC. All rights reserved.
# SPDX-License-Identifier: LicenseRef-AriaxBio-SAL-1.2
# Governed by the Ariax Bio Source-Available License 1.2 (see LICENSE).
#
# Upstream notices preserved per THIRD_PARTY_LICENSES.md (Sections 5 & 8):
# - Ported/transcribed from sokrypton/colabfold-cuda (Sergey Ovchinnikov,
#   "THE BEER-WARE LICENSE" Revision 42) and pairs with sokrypton/colabfold-cpp.
# - Implements the Mol-1 architecture by Molence Bio / Molence Research Team
#   (Apache-2.0; https://github.com/molence/Mol-1).

"""Drop-in ``cf-af3 --model=mol1`` CLI backed by vendored JAX + Pallas Mosaic on TPU.

Supports single-job execution and ``--batch=<file>`` persistent-weight execution:
weights are loaded once into TPU HBM and JIT-compiled executables are cached per static
input shape across all batch items.
"""
from __future__ import annotations

import json
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile
import time
from typing import Any, Sequence

import numpy as np

from .scoring import (
    build_contact_bins,
    build_tm_tables,
    build_token_frame_mask,
    load_score_atoms,
    score_sample,
    write_confidences,
    write_structure,
)
from .weights import load_featurised_dir, load_mol1_raw_tensors

_REPO_ROOT = Path(__file__).resolve().parents[2]

_HELP_TEXT = """cf-af3 (FreeBindCraft Mol-1 TPU JAX + Pallas Mosaic backend)

Usage:
  cf-af3 --model=mol1 --sequence=<A:B> [--template=...] [--a3m=...] [options]
  cf-af3 --model=mol1 --batch=<batch.txt> [options]
  cf-af3 --model=mol1 <featurised-dir> [options]

Options:
  --model=<name>         Model family (only `mol1` is supported by this TPU backend)
  --sequence=<seqs>      Colon-separated chain sequences (passed to af3-featurise)
  --job=<path>           AF3 JSON or mmCIF job file (passed to af3-featurise)
  --template=<spec>      Template specification (passed to af3-featurise)
  --a3m=<paths>          Comma-separated A3M files per chain (passed to af3-featurise)
  --out=<path>           Output .cif or .pdb path (default: fold.cif)
  --batch=<file>         Fold every `<out> <flags...>` line in one process (HBM-resident)
  --recycles=<N>         Number of trunk recycles (passes = recycles + 1; default: 3)
  --samples=<N>          Diffusion samples per seed (default: 1)
  --steps=<N>            Diffusion denoising steps (default: 200)
  --seed=<N>             Random seed (default: 42)
  --seeds=<s1,s2,...>    Comma-separated list of random seeds
  --defaults             Use Mol-1 paper defaults (recycles=19, samples=5, steps=200)
  --weights-dir=<dir>    Directory containing mol1.int8.bin.zst
  --f32                  Run full FP32 (default: BF16 pair/matmul + FP32 residuals)
  --no-fp8               Accepted for compatibility (TPU uses native BF16 MXUs)
  --memory=<GB>          Accepted for compatibility
  --help, -h             Show this help message
"""


def _resolve_af3_featurise() -> str:
    env_bin = str(os.environ.get("FREEBINDCRAFT_AF3_FEATURISE") or "").strip()
    if env_bin and os.path.isfile(env_bin) and os.access(env_bin, os.X_OK):
        return env_bin

    candidates: list[Path] = []
    cpp_dir = str(os.environ.get("FREEBINDCRAFT_COLABFOLD_CPP_DIR") or "").strip()
    if cpp_dir:
        candidates.append(Path(cpp_dir) / "featurise" / "af3-featurise")
    candidates.extend([
        _REPO_ROOT / ".local" / "colabfold-af3" / "featurise" / "af3-featurise",
        _REPO_ROOT / ".local" / "bin" / "af3-featurise",
        Path(os.path.expanduser("~/.local/bin/af3-featurise")),
    ])
    for cand in candidates:
        if cand.is_file() and os.access(cand, os.X_OK):
            return str(cand)

    found = shutil.which("af3-featurise")
    if found:
        return found
    raise FileNotFoundError(
        "Could not locate `af3-featurise` binary. Run:\n"
        "  bash extras/install_colabfold_af3.sh --tpu\n"
        "or set FREEBINDCRAFT_AF3_FEATURISE=/path/to/af3-featurise."
    )


def _featurise_env() -> dict[str, str]:
    env = dict(os.environ)
    if sys.platform == "darwin" and Path("/opt/homebrew/lib").is_dir():
        cur = env.get("DYLD_FALLBACK_LIBRARY_PATH", "")
        if "/opt/homebrew/lib" not in cur.split(":"):
            env["DYLD_FALLBACK_LIBRARY_PATH"] = f"/opt/homebrew/lib:{cur}" if cur else "/opt/homebrew/lib"
    return env


def _run_featurise(featurise_args: Sequence[str], out_dir: Path) -> None:
    feat_bin = _resolve_af3_featurise()
    cmd = [feat_bin, str(out_dir), "--family=mol1", "--no-weights", *featurise_args]
    proc = subprocess.run(cmd, env=_featurise_env(), capture_output=True, text=True, check=False)
    if proc.returncode != 0 or not (out_dir / "model.idx").is_file():
        detail = "\n".join(x for x in (proc.stderr.strip(), proc.stdout.strip()) if x).strip()
        raise RuntimeError(f"af3-featurise failed (exit {proc.returncode}): {detail[-600:]}")


def _parse_job_flags(argv: Sequence[str], defaults: dict[str, Any] | None = None) -> dict[str, Any]:
    cfg: dict[str, Any] = dict(defaults) if defaults is not None else {
        "model": "mol1",
        "recycles": 3,
        "samples": 1,
        "steps": 200,
        "seed": 42,
        "seeds": None,
        "out": "fold.cif",
        "weights_dir": None,
        "batch": None,
        "f32": False,
        "featurised_dir": None,
        "featurise_args": [],
        "_set_recycles": False,
        "_set_samples": False,
        "_set_steps": False,
        "_set_seed": False,
        "_use_defaults": False,
    }
    cfg["featurise_args"] = list(cfg.get("featurise_args") or [])

    i = 0
    args = list(argv)
    while i < len(args):
        tok = args[i]
        val: str | None = None
        if tok.startswith("--") and "=" in tok:
            flag, val = tok.split("=", 1)
        else:
            flag = tok

        def _need_val() -> str:
            nonlocal i
            if val is not None:
                return val
            if i + 1 >= len(args):
                raise ValueError(f"Missing value for {flag}")
            i += 1
            return args[i]

        if flag in ("-h", "--help"):
            cfg["help"] = True
        elif flag in ("--model", "--family"):
            cfg["model"] = _need_val().strip().lower()
        elif flag == "--recycles":
            cfg["recycles"] = int(_need_val())
            cfg["_set_recycles"] = True
        elif flag == "--samples":
            cfg["samples"] = int(_need_val())
            cfg["_set_samples"] = True
        elif flag == "--steps":
            cfg["steps"] = int(_need_val())
            cfg["_set_steps"] = True
        elif flag == "--seed":
            cfg["seed"] = int(_need_val())
            cfg["seeds"] = None
            cfg["_set_seed"] = True
        elif flag == "--seeds":
            parsed_seeds = [int(x.strip()) for x in _need_val().split(",") if x.strip()]
            if not parsed_seeds:
                raise ValueError("--seeds must specify at least one integer seed")
            cfg["seeds"] = parsed_seeds
            cfg["_set_seed"] = True
        elif flag == "--out":
            cfg["out"] = _need_val()
        elif flag in ("--weights-dir", "--weights"):
            cfg["weights_dir"] = _need_val()
        elif flag == "--batch":
            cfg["batch"] = _need_val()
        elif flag in ("--f32", "--exact"):
            cfg["f32"] = True
        elif flag == "--defaults":
            cfg["_use_defaults"] = True
        elif flag in ("--no-fp8", "--fast", "--fold"):
            pass
        elif flag in ("--memory", "--msa-draw"):
            _need_val()
        elif flag in ("--no-templates", "--search", "--search-templates", "--atomize"):
            cfg["featurise_args"].append(flag)
        elif flag in (
            "--sequence", "--job", "--template", "--a3m", "--paired-a3m", "--max-msa",
            "--searched", "--ccd", "--ligands", "--kinds", "--smiles",
            "--modify", "--template-slots", "--template-search-chains",
        ):
            if val is not None:
                cfg["featurise_args"].append(f"{flag}={val}")
            else:
                cfg["featurise_args"].append(f"{flag}={_need_val()}")
        elif not tok.startswith("-") and cfg["featurised_dir"] is None:
            cfg["featurised_dir"] = tok
        else:
            raise ValueError(f"Unknown argument: {tok}")
        i += 1

    if cfg.get("_use_defaults"):
        if not cfg.get("_set_recycles"):
            cfg["recycles"] = 19
        if not cfg.get("_set_samples"):
            cfg["samples"] = 5
        if not cfg.get("_set_steps"):
            cfg["steps"] = 200
    if int(cfg["recycles"]) < 0:
        raise ValueError(f"--recycles must be >= 0 (got {cfg['recycles']})")
    if int(cfg["samples"]) < 1:
        raise ValueError(f"--samples must be >= 1 (got {cfg['samples']})")
    if int(cfg["steps"]) < 1:
        raise ValueError(f"--steps must be >= 1 (got {cfg['steps']})")
    return cfg


def _seeds_from_job_json(featurise_args: Sequence[str]) -> list[int] | None:
    """Extract ``modelSeeds`` from an AF3 ``--job=<path>`` JSON when no CLI seed flag was given."""
    for arg in reversed(featurise_args):
        if not arg.startswith("--job="):
            continue
        job_path = Path(arg.split("=", 1)[1])
        if not job_path.is_file():
            return None
        try:
            payload = json.loads(job_path.read_text(encoding="utf-8"))
        except (OSError, ValueError):
            return None
        raw = payload.get("modelSeeds") if isinstance(payload, dict) else None
        if isinstance(raw, list):
            parsed = [
                int(x)
                for x in raw
                if (isinstance(x, (int, float)) and not isinstance(x, bool))
                or (isinstance(x, str) and x.strip().lstrip("-").isdigit())
            ]
            if parsed:
                return parsed
    return None


def _resolve_job_seeds(cfg: dict[str, Any]) -> list[int]:
    """Resolve effective seed list: CLI ``--seeds``/``--seed`` > ``--job`` ``modelSeeds`` > default."""
    if cfg.get("seeds"):
        return [int(x) for x in cfg["seeds"]]
    if cfg.get("_set_seed"):
        return [int(cfg["seed"])]
    job_seeds = _seeds_from_job_json(cfg.get("featurise_args") or ())
    if job_seeds:
        return job_seeds
    return [int(cfg["seed"])]


def _prng_key_for_seed(jax_mod, seed: int):
    lo = int(seed) & 0xFFFFFFFF
    hi = (int(seed) >> 32) & 0xFFFFFFFF
    key = jax_mod.random.PRNGKey(lo)
    return jax_mod.random.fold_in(key, hi) if hi else key


class _Mol1TpuRunner:
    """Persistent Mol-1 JAX + Pallas Mosaic runner with HBM-resident weights and JIT shape cache."""

    def __init__(self, weights_dir: str | None = None, *, f32: bool = False) -> None:
        import jax
        import jax.numpy as jnp
        from functions import pallas_tpu, tpu_utils
        from .model import pack_mol1_params, prepare_mol1_inputs, run_mol1_full

        # Enable JAX's persistent ABI-namespaced XLA compilation cache via jax.config
        # (effective even though jax was imported earlier by .weights).
        tpu_utils.enable_tpu_compilation_cache()

        # Eagerly initialize Pallas TPU info outside jax.jit so lazy import of
        # jax.experimental.pallas.tpu never mutates JAX's tracing context mid-trace
        # (which otherwise triggers a spurious Call-2 recompile in --batch mode).
        pallas_tpu._get_tpu_hw()

        self._jax = jax
        self._jnp = jnp
        self._prepare_inputs = prepare_mol1_inputs
        self._run_full = run_mol1_full
        self.pair_dtype = jnp.float32 if f32 else jnp.bfloat16
        self.param_dtype = jnp.float32 if f32 else jnp.bfloat16

        t0 = time.monotonic()
        raw_weights = load_mol1_raw_tensors(weights_dir, compute_dtype=self.param_dtype)
        self.params = pack_mol1_params(raw_weights)
        # Ensure packed weights are placed on accelerator HBM immediately and drop host dict
        del raw_weights
        self._jit_cache: dict[tuple[Any, ...], Any] = {}
        print(
            f"mol1_tpu: loaded weights in {time.monotonic() - t0:.2f}s "
            f"(backend={jax.default_backend()}, dtype={self.pair_dtype})",
            flush=True,
        )

    def _get_compiled(self, steps: int):
        key = (int(steps), self.pair_dtype)
        fn = self._jit_cache.get(key)
        if fn is None:
            jax = self._jax
            run_full = self._run_full
            pdt = self.pair_dtype
            fn = jax.jit(
                lambda params, inp, rng_keys: run_full(
                    params, inp, rng_keys=rng_keys, steps=int(steps), pair_dtype=pdt
                )
            )
            self._jit_cache[key] = fn
        return fn

    def fold_dir(
        self,
        data_dir: Path,
        *,
        out_path: str,
        recycles: int,
        samples: int,
        steps: int,
        seeds: Sequence[int],
    ) -> dict[str, Any]:
        t_start = time.monotonic()
        jax = self._jax
        jnp = self._jnp

        meta, tensors = load_featurised_dir(data_dir)
        t_len = int(meta["batch.tokens"])
        asym_out = tensors["batch.outputAsymId" if "batch.outputAsymId" in tensors else "batch.asymId"].reshape((t_len,))
        asym_global = tensors["batch.asymId"].reshape((t_len,))
        seq_mask = tensors["batch.seqMask"].reshape((t_len,))
        pred_atom_mask = tensors["batch.predDenseAtomMask"].reshape((t_len * int(meta["batch.dense"]),))

        layout, tm_global_tab, tm_chain_tab = build_tm_tables(asym_out, seq_mask)
        contact_bins = build_contact_bins(tensors.get("batch.contactClasses"), t_len, bins=64)
        frame_mask = build_token_frame_mask(meta, tensors)
        atoms, chains, links, chain_names = load_score_atoms(data_dir, meta, tensors)

        out_p = Path(out_path)
        stem = out_p.with_suffix("") if out_p.suffix.lower() in (".cif", ".pdb") else out_p
        ext = out_p.suffix if out_p.suffix.lower() in (".cif", ".pdb") else ".cif"
        many = (len(seeds) > 1) or (samples > 1)

        compiled = self._get_compiled(steps)
        n_passes = max(1, int(recycles) + 1)

        best_score = -float("inf")
        best_payload: dict[str, Any] | None = None
        best_coords: np.ndarray | None = None
        best_seed = int(seeds[0])
        best_sk = 0
        ranking_rows: list[str] = []

        for sd in seeds:
            inp = self._prepare_inputs(meta, tensors, seed=int(sd), n_passes=n_passes)
            inp["tm_global_tab"] = jnp.asarray(tm_global_tab, dtype=jnp.float32)
            inp["chain_of"] = jnp.asarray(layout.of, dtype=jnp.int32)
            inp["tm_chain_tab"] = jnp.asarray(tm_chain_tab, dtype=jnp.float32)
            inp["contact_bins"] = jnp.asarray(contact_bins, dtype=jnp.int32)

            base_key = _prng_key_for_seed(jax, int(sd))
            rng_keys = jax.random.split(base_key, int(samples))

            out_dev = compiled(self.params, inp, rng_keys)
            # Materialize results onto host NumPy
            coords_all = np.asarray(jax.device_get(out_dev["coords"]), dtype=np.float32)
            pae_all = np.asarray(jax.device_get(out_dev["pae"]), dtype=np.float32)
            tmg_all = np.asarray(jax.device_get(out_dev["tm_global"]), dtype=np.float32)
            tmc_all = np.asarray(jax.device_get(out_dev["tm_chain"]), dtype=np.float32)
            plddt_all = np.asarray(jax.device_get(out_dev["plddt"]), dtype=np.float32)
            contact_np = np.asarray(jax.device_get(out_dev["contact_probs"]), dtype=np.float32)

            for sk in range(int(samples)):
                sc = score_sample(
                    coords=coords_all[sk],
                    plddt=plddt_all[sk],
                    pae=pae_all[sk],
                    tm_global=tmg_all[sk],
                    tm_chain=tmc_all[sk],
                    contact_probs=contact_np,
                    layout=layout,
                    frame_mask=frame_mask,
                    seq_mask=seq_mask,
                    asym_global=asym_global,
                    pred_atom_mask=pred_atom_mask,
                    atoms=atoms,
                    chains=chains,
                )
                rscore = float(sc["ranking_score"])
                if not np.isfinite(rscore):
                    raise RuntimeError(f"Non-finite ranking_score for seed={sd} sample={sk}")

                if many:
                    tag = (f"_seed{sd}" if len(seeds) > 1 else "") + f"_sample{sk}"
                    s_path = "/dev/null" if out_path == "/dev/null" else f"{stem}{tag}{ext}"
                    s_order = write_structure(s_path, coords_all[sk], sc["plddt"], atoms, chains, links)
                    write_confidences(
                        s_path,
                        s_order,
                        meta=meta,
                        tensors=tensors,
                        layout=layout,
                        frame_mask=frame_mask,
                        chain_names=chain_names,
                        scores=sc,
                    )
                    ip_txt = f"  ipTM {sc['iptm']:.4f}" if np.isfinite(sc["iptm"]) else ""
                    print(
                        f"  seed {sd} sample {sk}: mean pLDDT {sc['mean_plddt']:.2f}  "
                        f"pTM {sc['ptm']:.4f}{ip_txt}  ranking {rscore:.4f} -> {s_path}",
                        flush=True,
                    )
                    ranking_rows.append(f"{sd},{sk},{rscore:.17g}")

                if best_payload is None or rscore > best_score:
                    best_score = rscore
                    best_payload = sc
                    best_coords = coords_all[sk]
                    best_seed = int(sd)
                    best_sk = int(sk)

        assert best_payload is not None and best_coords is not None
        if many and out_path != "/dev/null":
            Path(f"{stem}_ranking_scores.csv").write_text(
                "seed,sample,ranking_score\n" + "\n".join(ranking_rows) + "\n",
                encoding="utf-8",
            )

        top_order = write_structure(out_path, best_coords, best_payload["plddt"], atoms, chains, links)
        write_confidences(
            out_path,
            top_order,
            meta=meta,
            tensors=tensors,
            layout=layout,
            frame_mask=frame_mask,
            chain_names=chain_names,
            scores=best_payload,
        )

        dt_ms = (time.monotonic() - t_start) * 1000.0
        if many:
            print(f"  best: seed {best_seed} sample {best_sk}", flush=True)
        ip_txt = f"  ipTM {best_payload['iptm']:.4f}" if np.isfinite(best_payload["iptm"]) else ""
        print(
            f"mean pLDDT {best_payload['mean_plddt']:.2f}  pTM {best_payload['ptm']:.4f}"
            f"{ip_txt}  -> {out_path} ({dt_ms:.1f} ms)",
            flush=True,
        )
        return best_payload

    def fold_cfg(self, cfg: dict[str, Any]) -> dict[str, Any]:
        seeds = _resolve_job_seeds(cfg)
        if cfg.get("featurised_dir"):
            return self.fold_dir(
                Path(cfg["featurised_dir"]),
                out_path=str(cfg["out"]),
                recycles=int(cfg["recycles"]),
                samples=int(cfg["samples"]),
                steps=int(cfg["steps"]),
                seeds=seeds,
            )
        if not cfg.get("featurise_args"):
            raise ValueError("Provide --sequence=..., --job=..., or a featurised input directory.")
        with tempfile.TemporaryDirectory(prefix="mol1_tpu_feat_") as tmpdir:
            td = Path(tmpdir)
            _run_featurise(cfg["featurise_args"], td)
            return self.fold_dir(
                td,
                out_path=str(cfg["out"]),
                recycles=int(cfg["recycles"]),
                samples=int(cfg["samples"]),
                steps=int(cfg["steps"]),
                seeds=seeds,
            )


def main(argv: Sequence[str] | None = None) -> int:
    raw_args = list(sys.argv[1:] if argv is None else argv)
    if not raw_args or any(a in ("-h", "--help") for a in raw_args):
        print(_HELP_TEXT, end="")
        return 0

    try:
        cfg = _parse_job_flags(raw_args)
    except ValueError as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 2

    if cfg.get("model") != "mol1":
        print(
            f"Error: FreeBindCraft TPU backend supports --model=mol1 only (got --model={cfg.get('model')!r}).",
            file=sys.stderr,
        )
        return 2

    try:
        runner = _Mol1TpuRunner(weights_dir=cfg.get("weights_dir"), f32=bool(cfg.get("f32")))
    except Exception as exc:
        print(f"Error loading Mol-1 TPU weights: {exc}", file=sys.stderr)
        return 1

    batch_path = cfg.get("batch")
    if batch_path:
        bfile = Path(batch_path)
        if not bfile.is_file():
            print(f"Error: --batch file not found: {batch_path}", file=sys.stderr)
            return 1
        failures = 0
        for line_no, raw_line in enumerate(bfile.read_text(encoding="utf-8").splitlines(), start=1):
            stripped = raw_line.strip()
            if not stripped or stripped.startswith("#"):
                continue
            try:
                # Match native C++ cf-af3 whitespace splitting (preserves apostrophes/backslashes in paths).
                toks = stripped.split()
                if not toks:
                    continue
                line_out = toks[0]
                line_cfg = _parse_job_flags(toks[1:], defaults=cfg)
                if (
                    line_cfg.get("model") != cfg.get("model")
                    or line_cfg.get("weights_dir") != cfg.get("weights_dir")
                    or bool(line_cfg.get("f32")) != bool(cfg.get("f32"))
                ):
                    raise ValueError(
                        "Batch row cannot override --model, --weights-dir, or --f32 after runner initialization"
                    )
                line_cfg["out"] = line_out
                line_cfg["batch"] = None
                runner.fold_cfg(line_cfg)
            except Exception as exc:
                failures += 1
                print(f"Error on batch line {line_no}: {exc}", file=sys.stderr, flush=True)
        return 1 if failures else 0

    try:
        runner.fold_cfg(cfg)
    except Exception as exc:
        print(f"Error: {exc}", file=sys.stderr)
        return 1
    return 0


if __name__ == "__main__":
    raise SystemExit(main())
