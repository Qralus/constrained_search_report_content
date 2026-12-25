# aster2
Under development

Available as pre-release:
- ASTRAL (including wASTRAL)
- CASTER-site

## Baseline build in this package

This directory supplies the ASTER2 baseline. The package retains all 27 files in the upstream source tree. Changes to the upstream copy are confined to English translations of two sets of C++ comments and the Visual Studio filter labels. The [package source comparison](../ASTER_PS/provenance/package_verification.json) lists the precise files.

Start in the package root. On Windows, adjust the path to your complete WinLibs installation. The baseline builder uses the ASTER-PS build receipt to verify the compiler, build flags and ASTRAL scoring header.

```powershell
$compiler = 'C:\winlibs\mingw64\bin'
python -B ASTER_PS/build.py astral --compiler-bin $compiler
if ($LASTEXITCODE -ne 0) { throw 'ASTER-PS build failed' }
python -B benchmarks/simulation/original.py --compiler-bin $compiler
if ($LASTEXITCODE -ne 0) { throw 'ASTER2 build failed' }
```

The static baseline program is written to `benchmarks/simulation/baseline_static/astral.exe`. For the upstream Linux build, use `make -C aster2 astral` with a C++20 compiler. Run the baseline in a fresh output directory. The original program has no partial-split constraint option.

## Other upstream backends on Windows

The upstream makefile uses POSIX shell utilities. From PowerShell at the package root, the following command points the checked Windows builder at the original `aster2` source tree. It uses the upstream makefile's `-Ofast`, `-march=native`, C++20 and backend macros and adds static linking and launch checks. The output goes to `aster2/bin`. The paired ASTRAL comparison above uses `-O3` for both programs.

```powershell
python -B -c "from pathlib import Path; from ASTER_PS import build; build.HERE=Path('aster2').resolve(); build.OUT=build.HERE/'bin'; build.FLAGS[0]='-Ofast'; build.main()" --compiler-bin $compiler caster sister caster-dist
if ($LASTEXITCODE -ne 0) { throw 'Upstream backend build failed' }
```

The available targets are `astral`, `caster`, `sister` and `caster-dist`. To build the original ASTRAL with the upstream makefile flags, substitute `astral` for the final target list.
