/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "XRayIonicGasMix.hpp"
#include "Constants.hpp"
#include "DipolePhaseFunction.hpp"
#include "ElectronScatteringHelper.hpp"
#include "FatalError.hpp"
#include "LyUtils.hpp"
#include "MaterialState.hpp"
#include "NR.hpp"
#include "PhotonPacket.hpp"
#include "Random.hpp"
#include "StringUtils.hpp"
#include "VoigtProfile.hpp"
#include "XRayIonicGasResources.hpp"

////////////////////////////////////////////////////////////////////

XRayIonicGasMix::XRayIonicGasMix(SimulationItem* parent, string ions, vector<double> abundances, double temperature,
                                 ElectronScattering electronScattering, bool resonantScattering,
                                 std::shared_ptr<const XRayIonicGasResources> resources,
                                 std::shared_ptr<XRayIonicGasTable> table)
{
    _ions = ions;
    _abundances = abundances;
    _temperature = temperature;
    _electronScattering = electronScattering;
    _resonantScattering = resonantScattering;
    _resources = std::move(resources);
    _table = std::move(table);
    parent->addChild(this);
    this->setup();
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMix::setupSelfBefore()
{
    MaterialMix::setupSelfBefore();

    // parse the ions property
    auto ionNames = StringUtils::split(StringUtils::squeeze(ions()), ",");
    for (string& ionName : ionNames) ionName = StringUtils::squeeze(ionName);
    if (ionNames.empty()) throw FATALERROR("No ions specified");
    if (ionNames.size() != _abundances.size()) throw FATALERROR("Abundances must match amount of specified ions");
    int numListed = ionNames.size();

    if (!_table)
    {
        // for a standalone mix, load the resources for the ions with nonzero abundance only, and create a table
        // for the configured temperature
        vector<string> presentNames;
        for (int i = 0; i != numListed; i++)
        {
            if (_abundances[i] > 0.)
            {
                _ionIndexv.push_back(presentNames.size());
                _ionAbundancev.push_back(_abundances[i]);
                presentNames.push_back(ionNames[i]);
            }
        }
        _resources = std::make_shared<const XRayIonicGasResources>(this, presentNames, electronScattering(),
                                                                   resonantScattering());
        _table = std::make_shared<XRayIonicGasTable>(_resources.get(), temperature());
    }
    else
    {
        // for a member of a family, the resources hold all listed ions, in the same order
        if (_resources->numIons() != numListed) throw FATALERROR("Abundances must match the ions of the family");
        for (int i = 0; i != numListed; i++)
        {
            if (_abundances[i] > 0.)
            {
                _ionIndexv.push_back(i);
                _ionAbundancev.push_back(_abundances[i]);
            }
        }
    }

    // calculate the cross sections of the mix at every point of the internal wavelength grid, by adding the
    // cross sections of the ions with nonzero abundance weighted by their abundance; the table calculates the
    // cross sections of each ion when it is first needed
    int numLambda = _table->numLambda();
    vector<double> absv(numLambda, 0.);
    vector<double> scav(numLambda, 0.);
    int numPresent = _ionIndexv.size();
    for (int k = 0; k != numPresent; k++)
    {
        int i = _ionIndexv[k];
        double abundance = _ionAbundancev[k];
        _table->prepareIon(i);
        const auto& ionAbsv = _table->ionAbs(i);
        const auto& ionScav = _table->ionSca(i);
        for (int ell = 0; ell != numLambda; ell++)
        {
            absv[ell] += abundance * ionAbsv[ell];
            scav[ell] += abundance * ionScav[ell];
        }
    }
    _sigmav.resize(2 * numLambda);
    for (int ell = 0; ell != numLambda; ell++)
    {
        _sigmav[2 * ell] = absv[ell];
        _sigmav[2 * ell + 1] = scav[ell];
    }
}

////////////////////////////////////////////////////////////////////

XRayIonicGasMix::~XRayIonicGasMix() {}

////////////////////////////////////////////////////////////////////

int XRayIonicGasMix::indexForLambda(double lambda) const
{
    return _table->indexForLambda(lambda);
}

////////////////////////////////////////////////////////////////////

MaterialMix::MaterialType XRayIonicGasMix::materialType() const
{
    return MaterialMix::MaterialType::Gas;
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::hasPolarizedScattering() const
{
    return electronScattering() == ElectronScattering::FreeWithPolarization || resonantScattering();
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::hasResonantScattering() const
{
    return resonantScattering();
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::hasScatteringDispersion() const
{
    return true;
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::scatteringEmulatesSecondaryEmission() const
{
    return true;
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::mass() const
{
    return Constants::Mproton();
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::sectionAbs(double lambda) const
{
    int index = indexForLambda(lambda);
    if (index < 0) return 0.;
    return _sigmav[2 * index];
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::sectionSca(double lambda) const
{
    int index = indexForLambda(lambda);
    if (index < 0) return 0.;
    return _sigmav[2 * index + 1];
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::sectionExt(double lambda) const
{
    int index = indexForLambda(lambda);
    if (index < 0) return 0.;
    return static_cast<double>(_sigmav[2 * index]) + static_cast<double>(_sigmav[2 * index + 1]);
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::opacityAbs(double lambda, const MaterialState* state, const PhotonPacket* /*pp*/) const
{
    double number = state->numberDensity();
    return number > 0. ? sectionAbs(lambda) * number : 0.;
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::opacitySca(double lambda, const MaterialState* state, const PhotonPacket* /*pp*/) const
{
    double number = state->numberDensity();
    return number > 0. ? sectionSca(lambda) * number : 0.;
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::opacityExt(double lambda, const MaterialState* state, const PhotonPacket* /*pp*/) const
{
    double number = state->numberDensity();
    return number > 0. ? sectionExt(lambda) * number : 0.;
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMix::setScatteringInfoIfNeeded(const PhotonPacket* pp, const MaterialState* state,
                                                const double lambda) const
{
    auto scatinfo = pp->getScatteringInfo();

    if (!scatinfo->valid)
    {
        scatinfo->valid = true;

        // a scattering event can only occur at a wavelength with a nonzero scattering cross section,
        // which implies that the wavelength lies inside the internal wavelength grid
        int ell = indexForLambda(lambda);
        if (ell < 0) throw FATALERROR("Scattering event outside of the wavelength range of the X-ray ionic gas mix");

        // select the interacting ion from the scattering cross sections of the ions weighted by their abundance,
        // accumulating them in the same order as for the mix cross section, and stopping as soon as the target is
        // reached; if rounding of the stored mix cross section keeps the sum below the target, select the last ion
        // with nonzero cross section, so that an ion with zero cross section is never selected
        int numPresent = _ionIndexv.size();
        double ionTarget = random()->uniform() * _sigmav[2 * ell + 1];
        double ionSum = 0.;
        int k = 0;
        int kLast = 0;
        for (; k != numPresent; k++)
        {
            double sigma = _ionAbundancev[k] * _table->ionSca(_ionIndexv[k])[ell];
            if (sigma > 0.)
            {
                ionSum += sigma;
                kLast = k;
                if (ionSum > ionTarget) break;
            }
        }
        int i = _ionIndexv[k < numPresent ? k : kLast];

        // select the channel within that ion from the scattering cross sections of its channels, recalculated
        // at the same wavelength grid point as used for the table; never select a channel with zero cross section
        thread_local vector<double> t_sigmav;  // can be reused for all scattering events in a given execution thread
        double sum = _table->ionChannelSections(i, _table->sampleLambda(ell), t_sigmav);
        double target = random()->uniform() * sum;
        int numChannels = t_sigmav.size();
        int last = numChannels - 1;
        while (last > 0 && t_sigmav[last] == 0.) last--;
        int c = 0;
        double cumsum = 0.;
        for (; c < last; c++)
        {
            cumsum += t_sigmav[c];
            if (cumsum > target) break;
        }

        // convert the channel index within the ion to a global interaction index;
        // for photo-absorption, select the fluorescence transition from the distribution of the yields
        int numIons = _resources->numIons();
        int numFluo = _table->numFluorescence();
        int offset = _resources->hasElectronScattering() ? 1 : 0;
        const auto& paIndices = _table->paIndices(i);
        int numPa = paIndices.size();
        if (c < offset)
        {
            scatinfo->species = i;
        }
        else if (c < offset + numPa)
        {
            const auto& pa = _table->photoAbsorb(paIndices[c - offset]);
            int f = NR::locateClip(pa.cumYieldv, random()->uniform());
            scatinfo->species = numIons + pa.fluoIndices[f];
        }
        else
        {
            scatinfo->species = numIons + numFluo + _table->lineIndices(i)[c - offset - numPa];
        }

        // Compton scattering
        if (scatinfo->species < numIons)
        {
            scatinfo->velocity = _table->vtherm(_resources->Z(i)) * random()->maxwell();
        }
        // Fluorescent emission (scattering)
        else if (scatinfo->species < numIons + numFluo)
        {
            int f = scatinfo->species - numIons;
            const auto& fluo = _table->fluorescence(f);
            double lambda = fluo.lambda;
            double width = fluo.width;

            scatinfo->velocity = fluo.vth * random()->maxwell();

            if (width == 0.)
            {
                // for a zero-width line, simply copy the central wavelength
                scatinfo->lambda = lambda;
            }
            else
            {
                // otherwise sample a wavelength from the Lorentz line shape in energy space;
                // the tails of the Lorentz distribition are very long, occasionaly resulting in negative energies;
                // therefore we loop until the sampled wavelength is meaningful
                while (true)
                {
                    double center = XRayIonicGasResources::wavelengthToFromEnergy(lambda);
                    scatinfo->lambda =
                        XRayIonicGasResources::wavelengthToFromEnergy(center + width * random()->lorentz());
                    if (XRayIonicGasResources::nonZeroRange().contains(scatinfo->lambda)) break;
                }
            }
        }
        // Resonant scattering
        else
        {
            int r = scatinfo->species - numIons - numFluo;
            const auto& res = _table->resonant(r);

            int upper = res.lineIndex;
            int lower = NR::locateFail(*res.cumBranchingv, random()->uniform());

            if (lower == -1) throw FATALERROR("Sampling from resonant branching probability has failed");

            // if coherent (no branching)
            if (lower == upper)
            {
                scatinfo->lambda = 0.;  // inform scatter is coherent

                // determine whether this scattering event uses the dipole phase function
                scatinfo->dipole = random()->uniform() < res.dipoleFraction;

                // sample an atom velocity from the Voigt profile (the atom-frame frequency it also
                // returns is not needed here since the dipole choice above already used dipoleFraction)
                scatinfo->velocity =
                    LyUtils::sampleAtomVelocity(lambda, res.lambda, M_SQRT2 * res.vth, res.a, _table->temperature(),
                                                state->numberDensity(), pp->direction(), config(), random())
                        .first;
            }
            // if incoherent (branching)
            else
            {
                // find  index of the lower resonantParam
                int lr = r - (upper - lower);  // will work since resonantParamv is sorted using Z, N, lineIndex
                if (lr < 0 || lr >= _table->numResonant()) throw FATALERROR("upper/lower index out of range");

                const auto& lres = _table->resonant(lr);

                // a cascade erases the incoming direction and the atom-frame frequency, but not the velocity
                // of the absorbing atom, which also emits the photon; so we sample this velocity for the
                // absorbing (upper) transition as for coherent scattering, i.e. with the component along the
                // incoming direction drawn from the Voigt profile and the perpendicular components drawn from
                // the Maxwell distribution, but without the acceleration scheme, which is intended for coherent
                // scattering in the line core; the photon is then emitted isotropically at the wavelength of
                // the lower transition, Doppler shifted by this velocity
                Direction kin = pp->direction();
                double vD = M_SQRT2 * res.vth;
                double x = (res.lambda - lambda) / lambda * Constants::c() / vD;
                double upar = VoigtProfile::sample(res.a, x, random());
                Vec velocity = res.vth * random()->maxwell();
                velocity += (upar * vD - Vec::dot(velocity, kin)) * kin;

                scatinfo->lambda = lres.lambda;
                scatinfo->dipole = false;
                scatinfo->velocity = velocity;
            }
        }
    }
}

////////////////////////////////////////////////////////////////////

bool XRayIonicGasMix::peeloffScattering(double& I, double& Q, double& U, double& V, double& lambda, Direction bfkobs,
                                        Direction bfky, const MaterialState* state, const PhotonPacket* pp) const
{
    // draw a random scattering channel and atom velocity, unless a previous peel-off stored this already
    setScatteringInfoIfNeeded(pp, state, lambda);
    auto scatinfo = pp->getScatteringInfo();

    int numIons = _resources->numIons();
    int numFluo = _table->numFluorescence();

    // Compton scattering in electron rest frame; with support for polarization if enabled
    if (scatinfo->species < numIons)
    {
        int i = scatinfo->species;
        // transform the wavelength into the rest frame of the electron
        lambda = PhotonPacket::shiftedReceptionWavelength(lambda, pp->direction(), scatinfo->velocity);
        _resources->electronHelper()->peeloffScattering(I, Q, U, V, lambda, _resources->Z(i), _resources->N(i),
                                                        pp->direction(), bfkobs, bfky, pp);
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfkobs, scatinfo->velocity);
        return false;
    }

    // fluorescence
    else if (scatinfo->species < numIons + numFluo)
    {
        // unpolarized isotropic emission; the bias weight is trivially 1 and there is no contribution to Q, U, V
        I = 1.;

        // update the photon packet wavelength to the (possibly sampled) wavelength of this fluorescence transition
        lambda = scatinfo->lambda;
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfkobs, scatinfo->velocity);
        return true;
    }

    // resonant scattering
    else
    {
        if (scatinfo->dipole)
            _resources->dipolePhaseFunction()->peeloffScattering(I, Q, U, V, pp->direction(), bfkobs, bfky, pp);
        else
            // isotropic scattering removes polarization, so the contribution is trivially 1
            I = 1.;

        // if coherent (no branching)
        if (scatinfo->lambda == 0.)
            lambda = LyUtils::shiftWavelength(lambda, scatinfo->velocity, pp->direction(), bfkobs);
        // if incoherent (branching)
        else
            lambda = PhotonPacket::shiftedEmissionWavelength(scatinfo->lambda, bfkobs, scatinfo->velocity);

        return false;
    }
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMix::performScattering(double lambda, const MaterialState* state, PhotonPacket* pp) const
{
    // draw a random fluorescence channel and atom velocity, unless a previous peel-off stored this already
    setScatteringInfoIfNeeded(pp, state, lambda);
    auto scatinfo = pp->getScatteringInfo();

    // room for the outgoing direction
    Direction bfknew;

    // Compton scattering, with support for polarization if enabled:
    // determine the new propagation direction and wavelength, and if polarized, update the stokes vector
    int numIons = _resources->numIons();
    int numFluo = _table->numFluorescence();
    if (scatinfo->species < numIons)
    {
        int i = scatinfo->species;
        lambda = PhotonPacket::shiftedReceptionWavelength(lambda, pp->direction(), scatinfo->velocity);
        bfknew = _resources->electronHelper()->performScattering(lambda, _resources->Z(i), _resources->N(i),
                                                                 pp->direction(), pp);
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfknew, scatinfo->velocity);
    }

    // fluorescence, always unpolarized and isotropic
    else if (scatinfo->species < numIons + numFluo)
    {
        // clear the stokes vector (only relevant if polarization support is enabled)
        pp->setUnpolarized();

        // update the photon packet wavelength to the (possibly sampled) wavelength of this fluorescence transition
        lambda = scatinfo->lambda;
        bfknew = random()->direction();
        lambda = PhotonPacket::shiftedEmissionWavelength(lambda, bfknew, scatinfo->velocity);

        // indicate that this packet emulates secondary emission;
        pp->setEmulatedSecondaryOrigin(state->mediumIndex());
    }

    // resonant scattering
    else
    {
        if (scatinfo->dipole)
        {
            bfknew = _resources->dipolePhaseFunction()->performScattering(pp->direction(), pp);
        }
        else
        {
            bfknew = random()->direction();
            pp->setUnpolarized();
        }

        // if coherent (no branching)
        if (scatinfo->lambda == 0.)
            lambda = LyUtils::shiftWavelength(lambda, scatinfo->velocity, pp->direction(), bfknew);
        // if incoherent (branching)
        else
            lambda = PhotonPacket::shiftedEmissionWavelength(scatinfo->lambda, bfknew, scatinfo->velocity);
    }

    // execute the scattering event in the photon packet
    pp->scatter(bfknew, state->bulkVelocity(), lambda);
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasMix::indicativeTemperature(const MaterialState* /*state*/, const Array& /*Jv*/) const
{
    return temperature();
}

////////////////////////////////////////////////////////////////////
