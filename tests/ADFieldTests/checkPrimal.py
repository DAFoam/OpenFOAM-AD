#!/usr/bin/env python3
"""Run with stock v2506 sourced after building and renaming both AD libraries.

Allrun.sh passes --mode ADF or ADR from the corresponding AD environment.
Set FOAM_STOCK_DIR to override the container's stock OpenFOAM-v2506 location.

Run python3 tests/ADFieldTests/checkPrimal.py from the OpenFOAM-AD repo.
Use <UPPERCASE_SOLVER>_ADF or <UPPERCASE_SOLVER>_ADR for custom executable paths.
Use the regular solver executable in each build, not the derivative drivers.
"""
import argparse
from functools import lru_cache
import os
from pathlib import Path
import math
import shutil
import subprocess
import tempfile

here = Path(__file__).resolve().parent
channel = here.parent / "Channel"


def dictionary(path, body, kind="dictionary"):
    path.write_text(f"FoamFile\n{{ version 2.0; format ascii; class {kind}; object {path.name}; }}\n" + body)


def setup(case, name, variant):
    ami = variant == "cyclicAMI"
    totals = variant == "totalPressure"
    compressible = name.startswith("rho")
    transient = name in ("pimpleFoam", "rhoPimpleFoam")
    open_flow = variant in ("mixed", "freestream", "SST")
    rotating = variant == "MRF"
    # Each case uses a fresh mesh and the same decomposition in all builds.
    for directory in ("0", "system", "constant"):
        (case / directory).mkdir()
    system = case / "system"
    mesh_file = here / "blockMeshDict"
    if open_flow or rotating:
        mesh_file = here / ("blockMeshDict.mrf" if rotating else "blockMeshDict.open")
    elif totals:
        mesh_file = channel / "system/blockMeshDict"
    elif ami:
        mesh_file = here / "blockMeshDict.ami"
    mesh = mesh_file.read_text()
    if compressible and not totals:
        # Millimetre box to keep the laminar Reynolds number low.
        mesh += "\nscale 0.001;\n"
    (system / "blockMeshDict").write_text(mesh)
    schemes = "system.compressible" if compressible else "system.incompressible"
    shutil.copy(channel / schemes / "fvSchemes", system)
    if totals:
        path = system / "fvSchemes"
        path.write_text(path.read_text().replace("div(phi,U)", "div(phid,p) Gauss upwind;\n    div(phi,U)"))
    if transient:
        path = system / "fvSchemes"
        schemes_text = path.read_text().replace("steadyState", "Euler").replace("bounded Gauss", "Gauss")
        if compressible:
            schemes_text = schemes_text.replace("div(phi,U)", "div(phiv,p) Gauss upwind;\n    div(phi,U)")
        path.write_text(schemes_text)
    shutil.copy(channel / "system/decomposeParDict", system)
    # Use a fixed step and two pressure corrections at each of three times.
    dt = {"pimpleFoam": 0.01, "rhoPimpleFoam": 1e-6}.get(name, 1)
    dictionary(system / "controlDict", f"""
application {name};
startFrom startTime;
startTime 0;
stopAt endTime;
endTime {3*dt};
deltaT {dt};
timePrecision 9;
writeControl timeStep;
writeInterval 1;
writeFormat ascii;
writePrecision 17;
writeCompression off;
""")
    steps = tuple(f"{i*dt:.9g}" for i in (1, 2, 3))
    pressure = "100000" if compressible else "0"
    # The transonic pressure equation is asymmetric. Use GAMG as in Rotor37.
    pressure_solver = "solver PCG; preconditioner diagonal; maxIter %d;" % (60 if compressible else 8)
    if totals:
        pressure_solver = "solver GAMG; smoother GaussSeidel; maxIter 2;"
    if transient:
        pressure_solver = "solver PCG; preconditioner DIC; maxIter 20;"
    dictionary(system / "fvSolution", """
solvers
{
    "(U|e|rho|k|omega)(Final)?" { solver smoothSolver; smoother GaussSeidel; tolerance 1e-14; relTol 0; maxIter 2; }
    "(p|pFinal)" { %s tolerance 1e-14; relTol 0; }
}
PIMPLE { nOuterCorrectors 1; nCorrectors 2; nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue 0; }
SIMPLE { %s nNonOrthogonalCorrectors 0; pRefCell 0; pRefValue %s; }
relaxationFactors { fields { p 0.3; } equations { U 0.7; } }
""" % (pressure_solver, "consistent yes; transonic yes;" if totals else "", pressure))
    dictionary(case / "constant/turbulenceProperties", "simulationType laminar;\n")
    fields = {"U": ("volVectorField", "0 1 -1 0", "(0 0 0)", "fixedValue; value uniform (1 0 0)")}
    if compressible:
        # Heat the moving wall so the energy equation and perfect-gas density evolve.
        shutil.copy(channel / "constant/thermophysicalProperties", case / "constant")
        fields["p"] = ("volScalarField", "1 -1 -2 0", pressure, "zeroGradient")
        fields["T"] = ("volScalarField", "0 0 0 1", "300", "fixedValue; value uniform 310")
    else:
        dictionary(case / "constant/transportProperties", "transportModel Newtonian;\nnu 0.01;\n")
        fields["p"] = ("volScalarField", "0 2 -2 0", "0", "zeroGradient")
    if totals:
        # Rotor37 inlet without the rotor. Lower the outlet pressure to drive flow.
        fields["U"] = ("volVectorField", "0 1 -1 0", "(20 0 0)", "fixedValue; value uniform (0 0 0)")
        inlet = {
            "U": "pressureInletVelocity; value uniform (20 0 0)",
            "p": "totalPressure; p0 uniform 101325; value uniform 101325",
            "T": "totalTemperature; T0 uniform 300; gamma 1.4; value uniform 300",
        }
        outlet = {
            "U": "inletOutlet; inletValue uniform (0 0 0); value uniform (20 0 0)",
            "p": "fixedValue; value uniform 100000",
            "T": "zeroGradient",
        }
    if open_flow or rotating:
        setup_channel(case, variant)
        return steps
    periodic = '"(receiver|donor)" { type cyclicAMI; }' if ami else ""
    for field, (kind, dims, initial, wall) in fields.items():
        if totals:
            walls = wall if field == "U" else "zeroGradient"
            patches = f"""
    inlet {{ type {inlet[field]}; }}
    outlet {{ type {outlet[field]}; }}
    walls {{ type {walls}; }}"""
        else:
            patches = f"""
    bottom {{ type {wall}; }}
    sides {{ type symmetry; }}
    {periodic}
    front {{ type symmetryPlane; }}
    back {{ type symmetryPlane; }}"""
        dictionary(case / "0" / field, f"""
dimensions [{dims} 0 0 0];
internalField uniform {initial};
boundaryField
{{{patches}
}}
""", kind)
    return steps


def setup_channel(case, variant):
    """Write channel fields with mixed, freestream, SST or rotating boundaries."""
    speed = "(0 0 1)" if variant == "MRF" else "(1 0 0)"
    u_in = f"fixedValue; value uniform {speed}"
    u_out = "zeroGradient"
    p_in = "zeroGradient"
    p_out = "fixedValue; value uniform 0"
    sides = '"(front|back)" { type symmetryPlane; }'

    if variant == "mixed":
        u_in = u_out = "inletOutlet; inletValue uniform (1 0 0); value uniform (1 0 0)"
        p_in = p_out = "outletInlet; outletValue uniform 0; value uniform 0"
    elif variant == "freestream":
        u_in = u_out = "freestreamVelocity; freestreamValue uniform (1 0.1 0); value uniform (1 0.1 0)"
        p_in = p_out = "freestreamPressure; freestreamValue uniform 0; value uniform 0"
    elif variant == "SST":
        u_in = u_out = "pressureInletOutletVelocity; value uniform (1 0 0)"
        p_in = "fixedValue; value uniform 0.1"
        dictionary(case / "constant/transportProperties", "transportModel Newtonian;\nnu 0.00001;\n")
        dictionary(case / "constant/turbulenceProperties", """
simulationType RAS;
RAS { RASModel kOmegaSST; turbulence on; printCoeffs on; }
""")
    elif variant == "MRF":
        sides = '"sector.*" { type cyclic; }'
        dictionary(case / "constant/MRFProperties", """
rotatingZone
{
    cellZone rotor;
    active yes;
    nonRotatingPatches (inlet outlet);
    origin (0 0 0);
    axis (0 0 1);
    omega 0.5;
}
""")

    fields = {
        "U": ("0 1 -1", speed, u_in, u_out, "noSlip"),
        "p": ("0 2 -2", "0", p_in, p_out, "zeroGradient"),
    }
    if variant == "SST":
        for name, dims, value, wall in (
            ("k", "0 2 -2", "0.01", "kqRWallFunction"),
            ("omega", "0 0 -1", "10", "omegaWallFunction"),
            ("nut", "0 2 -1", "0.001", "nutUSpaldingWallFunction"),
        ):
            init = "value uniform " + value
            inlet = ("calculated" if name == "nut" else "fixedValue") + "; " + init
            outlet = inlet if name == "nut" else "zeroGradient"
            fields[name] = (dims, value, inlet, outlet, wall + "; " + init)

    for field, (dims, initial, inlet, outlet, wall) in fields.items():
        dictionary(case / "0" / field, f"""
dimensions [{dims} 0 0 0 0];
internalField uniform {initial};
boundaryField
{{
    inlet {{ type {inlet}; }}
    outlet {{ type {outlet}; }}
    walls {{ type {wall}; }}
    {sides}
}}
""", "volVectorField" if field == "U" else "volScalarField")


def run(case, *command, env=None):
    result = subprocess.run(command, cwd=case, env=env, stdout=subprocess.PIPE, stderr=subprocess.STDOUT, text=True)
    if result.returncode:
        print(result.stdout[-2500:])
        result.check_returncode()
    return result.stdout


def values(path, wall=False):
    # Compare round-trip doubles, ignoring file headers and formatting.
    text = path.read_text()
    if wall:
        # The wall function writes its result on the patch, outside internalField.
        patch = text.split("walls", 1)[1].split("}", 1)[0]
        if "nutUSpaldingWallFunction" not in patch:
            raise ValueError(f"Missing Spalding wall function in {path}")
        field = patch.split("value", 1)[1].split(";", 1)[0]
    else:
        field = text.split("internalField", 1)[1].split(";", 1)[0]
    data = field.split("(", 1)[1].replace("(", " ").replace(")", " ")
    result = list(map(float, data.split()))
    if not result or not all(map(math.isfinite, result)):
        raise ValueError(f"Empty or nonfinite field in {path}")
    return result


@lru_cache(maxsize=1)
def stock_environment():
    """Source stock OpenFOAM once, keeping its runtime paths separate from AD."""
    root = Path(os.environ.get("FOAM_STOCK_DIR", Path.home() / "dafoam/OpenFOAM/OpenFOAM-v2506"))
    # decomposePar also needs the ThirdParty and dummy library directories.
    output = subprocess.check_output([
        "bash", "-c", 'rc=$1; shift; . "$rc" >/dev/null && env -0', "bash", str(root / "etc/bashrc")
    ])
    return dict(os.fsdecode(entry).split("=", 1) for entry in output.split(b"\0") if entry)


def compare(name, ad_mode, variant=""):
    case_name = (name + " " + variant).strip()
    fields = ["U", "p", "phi"]
    if variant == "SST":
        fields.extend(["k", "omega", "nut", "nut.walls"])
    if name.startswith("rho"):
        fields.extend(["T", "rho"])
    appbin = Path(os.environ["FOAM_APPBIN"])
    stock = appbin
    stock_env = None
    if ad_mode:
        # CI builds one AD variant. Use the container's independent GCC/OpenMPI
        # stock installation, including when the AD job uses Intel MPI.
        stock_env = stock_environment()
        stock = Path(stock_env["FOAM_APPBIN"])
        solvers = {"stock": stock / name, ad_mode: appbin / name}
    else:
        platforms = here.parents[1] / "platforms"
        solvers = {"stock": stock / name}
        for mode in ("ADF", "ADR"):
            default = platforms / (os.environ["WM_OPTIONS"] + mode) / "bin" / name
            solvers[mode] = Path(os.environ.get(name.upper() + "_" + mode, default)).resolve()

    # Prevent a false pass if all three executables load the passive libraries.
    for mode, solver in solvers.items():
        suffix = "" if mode == "stock" else mode
        libs = run(here, "ldd", solver, env=stock_env if mode == "stock" else None)
        for library in ("libOpenFOAM", "libfiniteVolume"):
            if library + suffix + ".so" not in libs:
                raise RuntimeError(f"Unexpected {mode} linkage for {solver}\n{libs}")

    failed = False
    with tempfile.TemporaryDirectory() as tmp:
        base = Path(tmp) / "base"
        base.mkdir()
        steps = setup(base, name, variant)
        run(base, stock / "blockMesh", env=stock_env)
        run(base, stock / "decomposePar", env=stock_env)
        for ranks in (1, 4):
            reference = {}
            for mode, solver in solvers.items():
                case = Path(tmp) / f"{mode}-{ranks}"
                shutil.copytree(base, case)
                mpi = "mpirun.openmpi" if ad_mode and mode == "stock" else "mpirun"
                prefix = [] if ranks == 1 else [mpi, "-np", "4"]
                flags = [] if ranks == 1 else ["-parallel"]
                if variant in ("totalPressure", "mixed", "freestream", "SST") and mode != "stock":
                    # Read the same boundary dictionaries as the solver.
                    test = solver.parent / ("ADFieldTests" + mode)
                    options = ["-totals"] if variant == "totalPressure" else ["-openBC", variant]
                    output = run(case, *prefix, test, *options, *flags)
                    for line in output.splitlines():
                        if " derivative=" in line:
                            print(f"{mode} {ranks} rank(s) {line}")
                command = [*prefix, solver, *flags]
                log = run(case, *command, env=stock_env if mode == "stock" else None)
                method = "GAMG" if variant == "totalPressure" else "PCG"
                if variant == "MRF" and "creating MRF zone: rotatingZone" not in log:
                    raise RuntimeError("Missing rotating MRF zone")
                if variant == "SST" and "Selecting RAS turbulence model kOmegaSST" not in log:
                    raise RuntimeError("Missing kOmegaSST model")
                transient = name in ("pimpleFoam", "rhoPimpleFoam")
                if transient:
                    method = "DICPCG"
                if log.count(method + ":  Solving for p,") != (6 if transient else 3):
                    raise RuntimeError(f"{case_name} {mode} unexpected {method} solve count\n{log[-1400:]}")
                for field in fields:
                    data = []
                    for step in steps:
                        for rank in range(ranks):
                            root = case if ranks == 1 else case / f"processor{rank}"
                            wall = field == "nut.walls"
                            data.extend(values(root / step / ("nut" if wall else field), wall))
                    ref = reference.setdefault(field, data)
                    if len(data) != len(ref) or not any(data):
                        raise RuntimeError(f"Invalid {field} output")
                    if mode == "stock":
                        continue
                    errors = [abs(a-b) for a, b in zip(data, ref) if a != b]
                    print(
                        f"{case_name} {ranks} rank(s) {mode} {field}: {len(errors)}/{len(data)} different, "
                        f"max error {max(errors, default=0):.17g}"
                    )
                    failed |= bool(errors)
    return int(failed)


if __name__ == "__main__":
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--mode", choices=("ADF", "ADR"))
    mode = parser.parse_args().mode
    # Run all comparisons even if the first reports mismatched fields.
    failed = compare("simpleFoam", mode)
    failed |= compare("rhoSimpleFoam", mode)
    failed |= compare("simpleFoam", mode, "cyclicAMI")
    failed |= compare("rhoSimpleFoam", mode, "totalPressure")
    for variant in ("mixed", "freestream", "SST", "MRF"):
        failed |= compare("simpleFoam", mode, variant)
    failed |= compare("pimpleFoam", mode)
    failed |= compare("rhoPimpleFoam", mode)
    raise SystemExit(failed)
