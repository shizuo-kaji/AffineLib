"""AffineLib: Lie-theoretic parametrization of 3D affine transformations.

Default convention is column-vector left multiplication (p' = M @ p), matching
Kaji & Ochiai (SIAM J. Imaging Sciences, 2016). Pass `convention="row"` to
match legacy C++/Maya right multiplication (p' = p @ M).
"""
from __future__ import annotations

import importlib
import importlib.util
import os
from pathlib import Path
from typing import Any

from ._numpy import (
    blend_aff,
    blend_mat,
    blend_mat_lin,
    blend_quat,
    exp_se,
    exp_so,
    exp_sym,
    frechet_so,
    frechet_sym,
    hat_so,
    hat_sym,
    lerp_aff,
    linear_part,
    log_se,
    log_sec,
    log_so,
    log_soc,
    log_sym,
    pad,
    parametrise_aff,
    parametrise_gl,
    polar,
    trans_part,
    transform_points,
    unparametrise_aff,
    vee_so,
    vee_sym,
)

__version__ = "0.4.0"

__all__ = [
    "__version__",
    "pad",
    "linear_part",
    "trans_part",
    "transform_points",
    "hat_so",
    "vee_so",
    "hat_sym",
    "vee_sym",
    "exp_so",
    "log_so",
    "log_soc",
    "exp_se",
    "log_se",
    "log_sec",
    "exp_sym",
    "log_sym",
    "polar",
    "parametrise_gl",
    "parametrise_aff",
    "unparametrise_aff",
    "frechet_so",
    "frechet_sym",
    "blend_quat",
    "blend_mat",
    "blend_mat_lin",
    "blend_aff",
    "lerp_aff",
    "has_torch",
    "has_cpp",
    "load_cpp",
]

_CPP_MODULE: Any = None
_CPP_TRIED = False


def has_torch() -> bool:
    """Return True if PyTorch is installed and importable."""
    return importlib.util.find_spec("torch") is not None


def load_cpp() -> Any:
    """Lazily load the optional nanobind C++ extension (`_cpp`).

    Checks `affinelib._cpp` first, then `AFFINELIB_CPP_BUILD_DIR` (if set) via
    `spec_from_file_location` without mutating `sys.path`.
    """
    global _CPP_MODULE, _CPP_TRIED
    if _CPP_TRIED:
        return _CPP_MODULE
    _CPP_TRIED = True
    try:
        _CPP_MODULE = importlib.import_module(f"{__name__}._cpp")
        return _CPP_MODULE
    except ImportError:
        pass
    build_dir = os.environ.get("AFFINELIB_CPP_BUILD_DIR")
    if build_dir and Path(build_dir).is_dir():
        root = Path(build_dir).resolve()
        for ext_suffix in (".pyd", ".so", ".dylib"):
            for candidate in sorted(root.glob(f"_cpp*{ext_suffix}")):
                spec = importlib.util.spec_from_file_location("_cpp", candidate)
                if spec is None or spec.loader is None:
                    continue
                mod = importlib.util.module_from_spec(spec)
                spec.loader.exec_module(mod)
                _CPP_MODULE = mod
                return _CPP_MODULE
    return None


def has_cpp() -> bool:
    """Return True if the optional nanobind C++ extension is available."""
    return load_cpp() is not None
