"""Build and load the small selected-inverse kernel used in the Hartree iterations."""
import ctypes
import os
from pathlib import Path
import shutil
import subprocess
import sys
import tempfile


def load_kernel():
    source = Path(__file__).resolve().with_name("trace.cpp")
    suffix = ".dll" if os.name == "nt" else ".dylib" if sys.platform == "darwin" else ".so"
    target = source.with_name("cdw_trace" + suffix)
    if target.exists() and target.stat().st_mtime_ns >= source.stat().st_mtime_ns:
        return ctypes.CDLL(str(target))

    requested = os.environ.get("CXX")
    candidates = [requested] if requested else ["c++", "g++", "clang++", "cl"]
    compiler = next((path for name in candidates if (path := shutil.which(name))), None)
    if compiler is None:
        raise RuntimeError("Install a C++17 compiler or set CXX to its executable. "
                           "The saved-profile energy check requires only NumPy and SciPy.")
    # Build off to the side so an interrupted build cannot leave a partial library.
    with tempfile.TemporaryDirectory(dir=source.parent) as temp:
        output = Path(temp) / target.name
        if Path(compiler).stem.lower() == "cl":
            command = [compiler, "/nologo", "/LD", "/EHsc", "/O2", "/std:c++17",
                       str(source), "/link", "/OUT:" + str(output)]
        else:
            flags = ["-dynamiclib"] if sys.platform == "darwin" else ["-shared"]
            if os.name != "nt":
                flags.append("-fPIC")
            command = [compiler, "-O3", "-std=c++17", *flags, str(source), "-o", str(output)]
        subprocess.run(command, cwd=temp, check=True)
        os.replace(output, target)
    return ctypes.CDLL(str(target))
