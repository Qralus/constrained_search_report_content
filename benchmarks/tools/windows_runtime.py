"""Launch preparation for the project's bundled 64-bit WinLibs executables."""

import hashlib
import os
from pathlib import Path
from threading import Lock


# The three GCC 15.2.0 runtime files recorded in the paired benchmark's build
# manifest. libwinpthread can be an indirect dependency of libstdc++.
_BUNDLED_SHA256 = {
    "libgcc_s_seh-1.dll": "0e41bb41c8d5d5a1c16150cf860225e835ff8fdbb351073835bf45eaa8fe831d",
    "libstdc++-6.dll": "d1aebaa36202db736b96a7e4f491eb457256ff6e3cac8e225dae05790bacd147",
    "libwinpthread-1.dll": "a9230c9b3590af438066c18afa2185ac6c74b544f58606a0d20d80039b102179",
}
RUNTIME_DLLS = tuple(_BUNDLED_SHA256)
_mode_lock = Lock()


class RuntimeBundleError(OSError):
    """A native worker was not started because its runtime bundle is incomplete."""


def set_batch_error_mode():
    """Keep loader/crash errors in the batch process and its children on Windows."""
    if os.name != "nt":
        return
    import ctypes

    kernel = ctypes.windll.kernel32
    # SEM_FAILCRITICALERRORS, SEM_NOGPFAULTERRORBOX, SEM_NOOPENFILEERRORBOX.
    # Preserve existing flags. Set this on the launcher before spawning workers.
    with _mode_lock:
        current = kernel.GetErrorMode()
        kernel.SetErrorMode(current | 0x8003)


def _sha256(path):
    with path.open("rb") as stream:
        return hashlib.sha256(stream.read()).hexdigest()


def prepare_bundled_exe(exe, toolchain_bin=None):
    """Check the local WinLibs DLLs before starting a dynamically linked worker.

    The default fingerprints work on a machine without an installed compiler.
    Supply a different build's compiler bin directory to compare with that
    toolchain instead. Statically linked helpers only need set_batch_error_mode.
    """
    exe = Path(exe)
    if os.name != "nt":
        return exe
    set_batch_error_mode()
    exe = exe.resolve()
    source = Path(toolchain_bin).resolve() if toolchain_bin is not None else None
    problems = []
    if not exe.is_file():
        problems.append(f"missing executable: {exe}")
    for name, digest in _BUNDLED_SHA256.items():
        path = exe.parent / name
        if not path.is_file():
            problems.append(f"missing DLL: {path}")
            continue
        try:
            if source is not None:
                digest = _sha256(source / name)
            if _sha256(path) != digest:
                problems.append(f"DLL SHA-256 mismatch: {path}")
        except OSError as error:
            problems.append(str(error))
    if problems:
        raise RuntimeBundleError(
            f"Cannot launch {exe}. Stage the runtime DLLs from the build toolchain "
            "beside the executable.\n" + "\n".join(problems)
        )
    return exe
