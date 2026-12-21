"""Optional CMake + nanobind builder for `affinelib._cpp`.

Environment variable `AFFINELIB_WITH_CPP`:
  - "0"    : skip building the C++ extension (pure Python install).
  - "1"    : require building the C++ extension (fail if toolchain missing).
  - "auto" : (default) include the optional extension only when both `cmake`
             and `nanobind` are available in the active build environment;
             otherwise install cleanly as pure Python.
"""
from __future__ import annotations

import importlib.util
import os
import shutil
import subprocess
import sys
from pathlib import Path

from setuptools import Extension, setup
from setuptools.command.build_ext import build_ext


class CMakeExtension(Extension):
    def __init__(self, name: str, source_dir: str = ".", optional: bool = True) -> None:
        super().__init__(name, sources=[], optional=optional)
        self.source_dir = str(Path(source_dir).resolve())


class OptionalCMakeBuildExt(build_ext):
    def build_extension(self, ext: CMakeExtension) -> None:
        mode = os.environ.get("AFFINELIB_WITH_CPP", "auto").strip().lower()
        if mode == "0":
            return
        required = mode == "1"

        cmake = shutil.which("cmake")
        if cmake is None:
            if required:
                raise RuntimeError("AFFINELIB_WITH_CPP=1 but cmake was not found.")
            return
        if importlib.util.find_spec("nanobind") is None:
            if required:
                raise RuntimeError("AFFINELIB_WITH_CPP=1 but nanobind is not installed.")
            return

        ext_fullpath = Path(self.get_ext_fullpath(ext.name)).resolve()
        extdir = ext_fullpath.parent
        extdir.mkdir(parents=True, exist_ok=True)
        cfg = "Debug" if self.debug else "Release"
        build_temp = Path(self.build_temp).resolve() / ext.name
        build_temp.mkdir(parents=True, exist_ok=True)

        cmake_args = [
            f"-DCMAKE_BUILD_TYPE={cfg}",
            "-DAFFINELIB_BUILD_TESTS=OFF",
            "-DAFFINELIB_BUILD_PYTHON=ON",
            f"-DPython_EXECUTABLE={sys.executable}",
            f"-DCMAKE_LIBRARY_OUTPUT_DIRECTORY={extdir}",
            f"-DCMAKE_LIBRARY_OUTPUT_DIRECTORY_{cfg.upper()}={extdir}",
            f"-DCMAKE_RUNTIME_OUTPUT_DIRECTORY={extdir}",
            f"-DCMAKE_RUNTIME_OUTPUT_DIRECTORY_{cfg.upper()}={extdir}",
        ]
        try:
            subprocess.check_call([cmake, "-S", ext.source_dir, "-B", str(build_temp), *cmake_args])
            subprocess.check_call([cmake, "--build", str(build_temp), "--config", cfg, "--target", "_cpp"])
        except Exception:
            if required:
                raise
            print("[affinelib] Optional C++ extension build skipped; using pure NumPy backend.")


mode = os.environ.get("AFFINELIB_WITH_CPP", "auto").strip().lower()
can_try_cpp = (
    mode == "1"
    or (mode != "0" and shutil.which("cmake") is not None and importlib.util.find_spec("nanobind") is not None)
)
ext_modules = [CMakeExtension("affinelib._cpp", optional=(mode != "1"))] if can_try_cpp else []

setup(
    ext_modules=ext_modules,
    cmdclass={"build_ext": OptionalCMakeBuildExt},
)
