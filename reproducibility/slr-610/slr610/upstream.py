"""Load the byte-preserved 608 solver. Optional slow N=2 fallback."""
from pathlib import Path
import importlib.util
import sys
import types

SOURCE = Path(__file__).resolve().parents[1].parent/"TFT_SLR_608.py"

def load(N):
    try:
        import numba  # noqa: F401
    except ImportError:
        if N != 2:
            raise RuntimeError("Numba required for N=4/6. Install requirements.txt.")
        # Preserve the original file; execute with the JIT decorators
        # disabled only for tiny N=2. No Hamiltonian/probe modifications.
        code = SOURCE.read_text().replace("from numba import njit",
            "def njit(*args, **kwargs):\n    return lambda fn: fn")
        mod = types.ModuleType("slr608_python_fallback")
        mod.__file__ = str(SOURCE)
        exec(compile(code, str(SOURCE), "exec"), mod.__dict__)
        return mod
    spec = importlib.util.spec_from_file_location("TFT_SLR_608", SOURCE)
    mod = importlib.util.module_from_spec(spec)
    sys.modules[spec.name] = mod
    spec.loader.exec_module(mod)
    return mod
