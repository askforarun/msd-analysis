"""Conservative script memory estimates and best-effort host/job limit detection.

Estimates describe additional working memory, not a guaranteed process peak.
This module uses only the Python standard library.
"""
import math
import os
from pathlib import Path

GIB = 1024**3


def trajectory_memory_estimate(frames, atoms, last_lag, *, reader_atoms=0, fitting=False):
    """Allow coordinate copies, complex FFT arrays, padding/workspace and headroom."""
    fft_length = 1 << (2 * frames - 2).bit_length()
    frequencies = fft_length // 2 + 1
    coordinates = 24 * frames * atoms
    # Two real coordinate work arrays; up to four complex arrays during products;
    # extra padded FFT workspace; scalar lag/prefix arrays; reader/NoJump work.
    workspace = (16 * frames * atoms + 64 * frequencies * atoms
                 + 32 * fft_length * atoms + 128 * frames
                 + 256 * (last_lag + 1) + 128 * reader_atoms)
    peak = math.ceil(1.25 * (coordinates + workspace))
    fit_peak = fitting_memory_estimate(last_lag + 1)["estimated_peak_bytes"] if fitting else 0
    return {"kind": "trajectory", "frames": int(frames), "selected_atoms": int(atoms),
            "fft_length": fft_length, "coordinate_buffer_bytes": coordinates,
            "fft_and_reader_workspace_bytes": workspace, "headroom_factor": 1.25,
            "estimated_peak_bytes": max(peak, fit_peak + 32 * (last_lag + 1)),
            "note": "Additional working RAM estimate; reader allocations and FFT implementations can vary"}


def fitting_memory_estimate(rows):
    """Allow numeric vectors, fit/log/mask temporaries and segment-run diagnostics.

    The segment-count estimate assumes a normally sampled saved MSD curve.
    It is not a formal bound for irregular lag grids or arbitrary CSV fields.
    """
    segments = max(0, int(math.ceil(math.log2(max(1, rows)))))
    candidates = max(0, (segments - 2) * (segments - 1) // 2) if segments >= 3 else 0
    peak = 1024**2 + 512 * rows + 8192 * candidates
    return {"kind": "saved_curve", "rows": int(rows), "numeric_vectors_bytes": 16 * rows,
            "estimated_peak_bytes": peak,
            "note": "Additional working RAM estimate for numeric loading and fitting; not a formal bound"}


def available_memory(proc_root=Path("/proc"), cgroup_root=Path("/sys/fs/cgroup")):
    """Return the smallest readable free-memory or remaining hard-limit budget.

    Check host MemAvailable and every ancestor of the process's cgroup (v1/v2).
    RLIMIT_AS is included when current virtual size can be read. Missing sources
    are omitted rather than treating host RAM as an allocated scheduler budget.
    """
    sources = []
    try:
        for line in (proc_root / "meminfo").read_text().splitlines():
            if line.startswith("MemAvailable:"):
                sources.append({"source": "host MemAvailable", "bytes": int(line.split()[1]) * 1024})
                break
    except (OSError, ValueError):
        pass
    try:
        memberships = (proc_root / "self/cgroup").read_text().splitlines()
    except OSError:
        memberships = []
    for membership in memberships:
        fields = membership.split(":", 2)
        if len(fields) != 3:
            continue
        _, controllers, path = fields
        if controllers == "":
            base, limit_name, current_name = cgroup_root, "memory.max", "memory.current"
            cache_name = "inactive_file"
        elif "memory" in controllers.split(","):
            base, limit_name, current_name = cgroup_root / "memory", "memory.limit_in_bytes", "memory.usage_in_bytes"
            cache_name = "total_inactive_file"
        else:
            continue
        base = base.resolve()
        current = (base / path.lstrip("/")).resolve()
        while current == base or base in current.parents:
            try:
                limit = int((current / limit_name).read_text().strip())
                used = int((current / current_name).read_text().strip())
                if 0 < limit < 2**60:
                    inactive = None
                    try:
                        stats = dict(line.split() for line in (current / "memory.stat").read_text().splitlines())
                        inactive = int(stats[cache_name])
                        if inactive < 0:
                            inactive = None
                    except (OSError, ValueError, KeyError):
                        pass
                    working = max(0, used - inactive) if inactive is not None else used
                    sources.append({"source": f"cgroup {current}", "bytes": max(0, limit - working),
                                    "usage_bytes": used, "inactive_file_bytes": inactive,
                                    "inactive_file_accounted": inactive is not None})
            except (OSError, ValueError):
                pass  # includes v2's 'max' and inaccessible child cgroups
            if current == base:
                break
            current = current.parent
    try:
        import resource
        limit = resource.getrlimit(resource.RLIMIT_AS)[0]
        if limit != resource.RLIM_INFINITY and limit > 0:
            virtual = int((proc_root / "self/statm").read_text().split()[0]) * os.sysconf("SC_PAGE_SIZE")
            sources.append({"source": "RLIMIT_AS remaining virtual memory", "bytes": max(0, limit - virtual)})
    except (ImportError, AttributeError, OSError, ValueError):
        pass
    return {"available_bytes": min(s["bytes"] for s in sources) if sources else None,
            "sources": sources}


def memory_preflight(estimate, limit_gib=None):
    """Reserve 20% of detected availability; an explicit cap can only tighten it."""
    if limit_gib is not None and (not math.isfinite(limit_gib) or limit_gib <= 0):
        raise ValueError("MEMORY_LIMIT_GIB must be finite and positive")
    detected = available_memory()
    budgets = []
    if detected["available_bytes"] is not None:
        budgets.append(int(0.8 * detected["available_bytes"]))
    # Convert via an exact ratio: multiplying a finite huge float by GiB can overflow.
    if limit_gib is not None:
        numerator, denominator = float(limit_gib).as_integer_ratio()
        user_limit = numerator * GIB // denominator
    else:
        user_limit = None
    if user_limit is not None:
        budgets.append(user_limit)
    budget = min(budgets) if budgets else None
    return {**estimate, "detected_available_bytes": detected["available_bytes"],
            "availability_sources": detected["sources"], "reserve_fraction": 0.2,
            "user_limit_bytes": user_limit, "budget_bytes": budget,
            "fits_budget": estimate["estimated_peak_bytes"] <= budget if budget is not None else None}


def memory_message(report):
    message = f"Memory preflight: estimated additional peak {report['estimated_peak_bytes'] / GIB:.3g} GiB"
    if report["budget_bytes"] is not None:
        return message + f"; budget {report['budget_bytes'] / GIB:.3g} GiB."
    return message + "; availability unknown. Set MEMORY_LIMIT_GIB to enforce a budget."
