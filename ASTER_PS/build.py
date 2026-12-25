"""Build static Windows targets and inspect native imports before execution."""
import argparse
import ctypes
from datetime import datetime, timezone
from hashlib import sha256
import json
import os
from pathlib import Path
import re
import shutil
import subprocess
import sys
import tempfile
import time

HERE = Path(__file__).resolve().parent
OUT = HERE / 'bin'
TOOLS = HERE.parent / 'benchmarks' / 'tools'
WINLIBS = Path(os.environ.get('WINLIBS_BIN', HERE.parent / 'aster2/benchmarks/toolchains/winlibs-gcc15/mingw64/bin'))
TARGETS = ('astral', 'caster', 'sister', 'caster-dist')
FLAGS = ['-O3', '-march=native', '-std=c++20', '-static', '-static-libgcc', '-static-libstdc++']
SYSTEM = {'kernel32.dll', 'msvcrt.dll', 'ucrtbase.dll', 'advapi32.dll', 'user32.dll', 'bcrypt.dll'}

if (TOOLS / 'windows_runtime.py').is_file():
    sys.path.insert(0, str(TOOLS))
    from windows_runtime import (RUNTIME_DLLS, RuntimeBundleError,
                                 prepare_bundled_exe, set_batch_error_mode)
else:  # Standalone copy of ASTER-PS with a local WinLibs installation.
    RUNTIME_DLLS = ('libgcc_s_seh-1.dll', 'libstdc++-6.dll', 'libwinpthread-1.dll')

    class RuntimeBundleError(OSError):
        pass

    def set_batch_error_mode():
        kernel = ctypes.windll.kernel32
        kernel.SetErrorMode(kernel.GetErrorMode() | 0x8003)

    def prepare_bundled_exe(exe, toolchain_bin):
        missing = [p for p in (exe, *(exe.parent / d for d in RUNTIME_DLLS)) if not p.is_file()]
        if missing:
            raise RuntimeBundleError('Missing files: ' + ', '.join(map(str, missing)))
        for d in RUNTIME_DLLS:
            if digest(exe.parent / d) != digest(toolchain_bin / d):
                raise RuntimeBundleError('WinLibs runtime mismatch: ' + d)


def digest(p):
    return sha256(p.read_bytes()).hexdigest()


def clean_env():
    win = Path(os.environ['SystemRoot'])
    return dict(os.environ, PATH=os.pathsep.join(map(str, [win / 'System32', win])))


def run(cmd, cwd, env, timeout=300):
    p = subprocess.run(list(map(str, cmd)), cwd=cwd, env=env, timeout=timeout,
                       capture_output=True, encoding='utf-8', errors='replace')
    if p.returncode:
        raise RuntimeError(f'{cmd[0]} failed ({p.returncode})\n{p.stdout[-3000:]}\n{p.stderr[:10000]}')
    return p.stdout, p.stderr


def import_check(dlls):
    unexpected = [d for d in dlls if d.lower() not in SYSTEM and
                  not d.lower().startswith('api-ms-win-')]
    if unexpected or not dlls:
        raise RuntimeError(f'Unexpected or missing PE imports: {dlls}')


def checked_exe(target='astral'):
    """Check the installed static executable against its preflight record."""
    set_batch_error_mode()
    exe = OUT / (target + '.exe')
    info = json.loads(exe.with_suffix('.json').read_text(encoding='utf-8'))
    import_check(info['imports'])
    if digest(exe) != info['exe_sha256']:
        raise RuntimeError(f'Executable changed, rebuild {exe}')
    return exe


def preflight(tools, stage):
    set_batch_error_mode()
    compiler, inspect = tools / 'g++.exe', tools / 'objdump.exe'
    for tool in (compiler, inspect):
        prepare_bundled_exe(tool, tools)
    for name in ('libzstd.dll', 'zlib1.dll'):
        if not (tools / name).is_file():
            raise RuntimeBundleError(f'Incomplete WinLibs installation: {tools / name}')
    # A copy without any runtime files must fail before the first child launch.
    empty = stage / 'missing'
    empty.mkdir()
    probe = empty / inspect.name
    shutil.copyfile(inspect, probe)
    try:
        prepare_bundled_exe(probe, tools)
    except RuntimeBundleError as e:
        if not all(name in str(e) for name in RUNTIME_DLLS):
            raise
    else:
        raise RuntimeError('Incomplete bundle passed preflight')
    env = clean_env()
    env['PATH'] = str(tools) + os.pathsep + env['PATH']
    return compiler, inspect, env


def build(target, src, stage, toolchain, smoke):
    compiler, inspect, env = toolchain
    flags = [*FLAGS, '-I', str(HERE / 'src'), '-I', str(HERE)]
    if target in TARGETS and target != 'caster-dist':
        flags.append('-D' + target.upper())
    output = stage / (target + '.exe')
    sources = [src]
    for folder in ('src', 'constrained_search', 'divide'):
        sources.extend(sorted((HERE / folder).rglob('*.hpp')))
    record = dict(target=target, compiler=str(compiler), compiler_sha256=digest(compiler),
                  flags=flags, missing_dll_test=list(RUNTIME_DLLS),
                  source_sha256={os.path.relpath(s, HERE): digest(s) for s in sources},
                  started=datetime.now(timezone.utc).isoformat())
    print(f'Compiling {target} ...', flush=True)
    start = time.perf_counter()
    _, warnings = run([compiler, *flags, src, '-o', output], HERE, env)
    record['seconds'] = time.perf_counter() - start
    if warnings:
        record['warnings'] = warnings
    pe, _ = run([inspect, '-p', output], HERE, env)
    record['imports'] = re.findall(r'DLL Name:\s*(\S+)', pe)
    import_check(record['imports'])
    record['exe_sha256'] = digest(output)
    receipt = output.with_suffix('.json')
    receipt.write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
    exe = OUT / output.name
    output.replace(exe)
    receipt.replace(exe.with_suffix('.json'))
    if smoke:
        args = ['-h'] if target in TARGETS else []
        stdout, stderr = run([checked_exe(target), *args], stage, clean_env())
        if not args:
            print(stdout + stderr, flush=True)
        record['smoke'] = dict(args=args, cwd=str(stage), path=clean_env()['PATH'], exit_code=0,
                               output=(stdout + stderr)[:1000])
        exe.with_suffix('.json').write_text(json.dumps(record, indent=2) + '\n', encoding='utf-8')
    print(f"Verified {exe} ({record['seconds']:.2f}s). Imports: {record['imports']}", flush=True)


def main():
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument('targets', nargs='*', help=', '.join(TARGETS) + ' (default: all)')
    parser.add_argument('--compiler-bin', type=Path, default=WINLIBS)
    parser.add_argument('--extra', type=Path, action='append', default=[],
                        help='Additional C++ program, relative to ASTER_PS or absolute')
    parser.add_argument('--run-extra', action='store_true', help='Run extra programs with no arguments')
    args = parser.parse_args()
    if os.name != 'nt':
        parser.error('Use make on non-Windows platforms.')
    targets = args.targets or ([] if args.extra else TARGETS)
    programs = {}
    for name in targets:
        if name not in TARGETS:
            parser.error(f'Unknown target {name}')
        programs[name] = HERE / 'src' / ('caster-dist.cpp' if name == 'caster-dist' else 'driver.cpp')
    for extra in args.extra:
        src = (HERE / extra).resolve()
        if src.stem in TARGETS or src.stem in programs or not src.is_file():
            parser.error(f'Invalid or duplicate extra target {src}')
        programs[src.stem] = src
    OUT.mkdir(exist_ok=True)
    with tempfile.TemporaryDirectory(dir=OUT) as tmp:
        stage = Path(tmp)
        tools = preflight(args.compiler_bin.resolve(), stage)
        for name, src in programs.items():
            build(name, src, stage, tools, name in TARGETS or args.run_extra)


if __name__ == '__main__':
    main()
