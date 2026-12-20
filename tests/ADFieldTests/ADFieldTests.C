// Regression tests for the AD scalar and finite-volume operations used by DAFoam.
#include "fvCFD.H"
#include "wallDist.H"
#include "cyclicAMIFvPatch.H"

int main(int argc, char *argv[])
{
    argList::addOption("openBC", "case", "Check mixed, freestream or SST open boundaries");
    argList::addBoolOption("totals", "Check inlet total pressure and temperature");
    argList::addBoolOption("amiField", "Differentiate periodic AMI field transfer");
    argList::addBoolOption("amiMesh", "Differentiate periodic AMI overlap weights");
    argList::addBoolOption("centres", "Check mesh motion without wall-distance propagation");
    #include "setRootCaseLists.H"
    #include "createTime.H"
    #include "createMesh.H"

    // Report each failing operation and propagate failures from any MPI rank.
    label failures = 0;
    auto check = [&](const char* name, double actual, double expected)
    {
        if (!(std::abs(actual - expected) < 1e-11))
        {
            if (failures < 8) Pout << "FAIL " << name << ": got " << actual
                 << ", expected " << expected << endl;
            ++failures;
        }
    };

    // All ranks share the same design variable. Seed a global output only once.
    auto differentiate = [&](const char* name, auto function, double ref, double slope)
    {
        scalar x = 2.0;
#ifdef CODI_ADR
        auto& tape = scalar::getTape();
        tape.reset();
        tape.setActive();
        tape.registerInput(x);
#else
        x.setGradient(1.0);
#endif
        scalar result = function(x);
#ifdef CODI_ADR
        tape.registerOutput(result);
        tape.setPassive();
        if (Pstream::master())
        {
            result.setGradient(1.0);
        }
        tape.evaluate();
        scalar derivative = x.getGradient();
        reduce(derivative, sumOp<scalar>());
        const double grad = derivative.getValue();
#else
        const double grad = result.getGradient();
#endif
        Info << name << " value=" << result << " derivative=" << grad << endl;
        check(name, result.getValue(), ref);
        check(name, grad, slope);
    };

    if (args.found("openBC"))
    {
        // Read the same boundary dictionaries as simpleFoam, with known cell
        // values and nonzero fluxes on either side of the switching point.
        const word variant = args.get<word>("openBC");
        for (const bool inflow : {true, false})
        {
            const word side = inflow ? "inlet" : "outlet";
            const label patchi = mesh.boundaryMesh().findPatchID(side);
            double ref, slope;
            if (variant == "freestream")
            {
                // Up=(3,2*x,0). At x=2 the velocity mixing fraction is
                // a=1/2 +/- 3/10, with da/dx = -/+ 12/125.
                const double a = inflow ? 0.8 : 0.2;
                const double da = inflow ? -0.096 : 0.096;
                ref = 2 + 2.1*a;
                slope = 1 + a + 2.1*da;
            }
            else if (variant == "mixed")
            {
                // inletOutlet fixes U on inflow, outletInlet fixes p on outflow.
                ref = inflow ? 4 : 2;
                slope = inflow ? 2 : 1;
            }
            else
            {
                // pressureInletOutletVelocity removes tangential inflow only.
                ref = inflow ? 2 : 4;
                slope = inflow ? 1 : 2;
            }

            differentiate(side.c_str(), [&](const scalar& x)
            {
                surfaceScalarField phi
                (
                    IOobject("phi", runTime.timeName(), mesh),
                    mesh, dimensionedScalar(dimVolume/dimTime, inflow ? -1 : 1)
                );
                volVectorField U(IOobject("U", runTime.timeName(), mesh, IOobject::MUST_READ), mesh);
                volScalarField p(IOobject("p", runTime.timeName(), mesh, IOobject::MUST_READ), mesh);
                U.primitiveFieldRef() = vector(x, x, 0);
                p.primitiveFieldRef() = x;
                auto& up = U.boundaryFieldRef()[patchi];
                auto& pp = p.boundaryFieldRef()[patchi];
                // Both freestream conditions must see the same incident angle.
                up == vector(3, 2*x, 0);
                pp.evaluate();
                up.evaluate();
                scalarField response(up.size());
                forAll(up, i)
                {
                    response[i] = up[i].y() + (variant == "SST" ? up[i].x() : 2*pp[i]);
                }
                return gAverage(response);
            }, ref, slope);
        }
        reduce(failures, sumOp<label>());
        return failures ? 1 : 0;
    }

    if (args.found("totals"))
    {
        // Exercise the actual patch fields from the compressible case. Hold
        // rho and psi fixed to isolate the derivative with respect to speed.
        const label inlet = mesh.boundaryMesh().findPatchID("inlet");
        auto totalBC = [&](const word& name, const scalar& x)
        {
            volVectorField U
            (
                IOobject("U", runTime.timeName(), mesh),
                mesh, dimensionedVector(dimVelocity, vector(10*x, 0, 0))
            );
            volScalarField rho
            (
                IOobject("rho", runTime.timeName(), mesh),
                mesh, dimensionedScalar(dimDensity, 1.0)
            );
            volScalarField psi
            (
                IOobject("thermo:psi", runTime.timeName(), mesh),
                mesh, dimensionedScalar(dimDensity/dimPressure, 1e-5)
            );
            surfaceScalarField phi
            (
                IOobject("phi", runTime.timeName(), mesh),
                mesh, dimensionedScalar(dimMass/dimTime, -1.0)
            );
            volScalarField field
            (
                IOobject(name, runTime.timeName(), mesh, IOobject::MUST_READ), mesh
            );
            auto& bc = field.boundaryFieldRef()[inlet];
            bc.updateCoeffs();
            // With outward flux both conditions must return the supplied total.
            scalar mean = gAverage(static_cast<const scalarField&>(bc));
            bc.evaluate();
            phi.boundaryFieldRef()[inlet] == scalar(1);
            bc.updateCoeffs();
            forAll(bc, i)
            {
                check("outflow total", bc[i].getValue(), name == "p" ? 101325 : 300);
            }
            return mean;
        };

        // U=10*x, x=2. Without a psi entry totalPressure uses p0-rho*U^2/2.
        differentiate("totalPressure", [&](const scalar& x)
        {
            return totalBC("p", x);
        }, 101125, -200);

        // T = T0/(1 + psi*(gamma-1)/gamma*U^2/2).
        const double q = 0.5*1e-5*(0.4/1.4)*400;
        differentiate("totalTemperature", [&](const scalar& x)
        {
            return totalBC("T", x);
        }, 300/(1+q), -300*q/((1+q)*(1+q)));

        reduce(failures, sumOp<label>());
        return failures ? 1 : 0;
    }

    // On the lowest receiver face [0,1/4], the donor strips overlap
    // in fractions 4/15, 8/15 and 3/15. Change either the middle value
    // or the edge at y=1/5 while keeping the overlap topology fixed.
    const bool amiMesh = args.found("amiMesh");
    if (amiMesh || args.found("amiField"))
    {
        differentiate(amiMesh ? "AMI mesh" : "AMI field", [&](const scalar& x)
        {
            pointField points(mesh.points());
            for (point& p : points)
            {
                if (p.x() > 0.99 && mag(p.y() - 0.2) < 1e-10)
                {
                    p.y() = amiMesh ? scalar(x/10) : scalar(0.2);
                }
            }
            mesh.movePoints(points);

            const auto& patch = refCast<const cyclicAMIFvPatch>
            (
                mesh.boundary()[mesh.boundaryMesh().findPatchID("receiver")]
            );
            const auto& donor = patch.neighbPatch();
            scalarField values(donor.size(), 4.0);
            forAll(values, i)
            {
                const scalar y = donor.Cf()[i].y();
                if (y < 0.07) values[i] = 1.0;
                else if (y < 0.2) values[i] = amiMesh ? scalar(2) : x;
            }
            const auto mapped = patch.interpolate(values);
            scalar result = 0;
            forAll(patch, i)
            {
                if (patch.Cf()[i].y() < 0.25) result += mapped()[i];
            }
            reduce(result, sumOp<scalar>());
            return result;
        }, 32.0/15, amiMesh ? (2.0 - 4.0)/0.25/10 : 8.0/15);

        reduce(failures, sumOp<label>());
        return failures ? 1 : 0;
    }

    // PCG uses gSumProd. Signed entries distinguish multiplication from logical AND.
    differentiate("gSumProd", [&](const scalar& x)
    {
        scalarField a({x, -3.0, 0.0});
        scalarField b({-2.0, x, 4.0});
        check("sumProd", sumProd(a, b).getValue(), -10.0);
        return gSumProd(a, b);
    }, -10.0*Pstream::nProcs(), -5.0*Pstream::nProcs());

    // Stretch the unit box vertically. The mean distance is half its height.
    const bool centres = args.found("centres");
    differentiate(centres ? "cell centres" : "meshWave", [&](const scalar& height)
    {
        pointField points(mesh.points());
        for (point& p : points)
        {
            p.y() *= height;
        }
        mesh.movePoints(points);
        if (centres)
        {
            return gAverage(mesh.C().primitiveField().component(vector::Y)());
        }
        const auto& y = wallDist::New(mesh).y();
        forAll(y, celli)
        {
            check("wall distance", y[celli].getValue(), mesh.C()[celli].y().getValue());
        }
        return gAverage(y.primitiveField());
    }, 1.0, 0.5);

    if (centres)
    {
        reduce(failures, sumOp<label>());
        return failures ? 1 : 0;
    }

    // Check matrix coefficients directly. Errors can cancel in the residual.
    const auto& y = wallDist::New(mesh).y();
    label nSym = 0, nPlane = 0;
    for (const auto& field : y.boundaryField())
    {
        const auto& patch = field.patch();
        if (patch.type() == "symmetry")
        {
            nSym += patch.size();
        }
        else if (patch.type() == "symmetryPlane")
        {
            nPlane += patch.size();
        }
        else
        {
            continue;
        }
        const auto value = field.valueInternalCoeffs(patch.weights());
        const auto gradient = field.gradientInternalCoeffs();
        forAll(field, facei)
        {
            check("scalar symmetry value", value()[facei].getValue(), 1.0);
            check("scalar symmetry gradient", gradient()[facei].getValue(), 0.0);
        }
    }
    reduce(nSym, sumOp<label>());
    reduce(nPlane, sumOp<label>());
    check("symmetry faces", nSym, 24);
    check("symmetryPlane faces", nPlane, 128);

    reduce(failures, sumOp<label>());
    Info << "ADFieldTests: " << failures << " failures" << endl;
    return failures ? 1 : 0;
}
