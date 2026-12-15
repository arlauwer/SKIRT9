/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "XRayIonicGasResources.hpp"
#include "AtomUtils.hpp"
#include "Configuration.hpp"
#include "DipolePhaseFunction.hpp"
#include "ElectronScatteringHelper.hpp"
#include "FatalError.hpp"
#include "FilePaths.hpp"
#include "Log.hpp"
#include "LyUtils.hpp"
#include "Random.hpp"
#include "TextInFile.hpp"
#include <set>
#include <unordered_map>
#include <unordered_set>

////////////////////////////////////////////////////////////////////

namespace
{
    // ---- hardcoded configuration constants ----

    constexpr int numAtoms = 30;  // maximum atomic number used in this class

    // number of wavelengths per dex in high-resolution grid
    constexpr size_t numWavelengthsPerDex = 2500;

    // maximum energy for validity of the photo-absorption cross section formula (eV)
    constexpr double maxPhotoAbsorbEnergy = 5e5;

    // ---- common helper resources----

    // calculate the Voigt a parameter
    constexpr double voigtA(double lamGamma, double vth)
    {
        return lamGamma / (4. * M_PI * vth * M_SQRT2);
    }

    // Return the dipole fraction of the angular redistribution matrix for an
    // electric-dipole transition J_l -> J_u.
    //
    // Following Hamilton (1947), the E1 redistribution matrix is written as a
    // weighted sum of the monopole and dipole terms. Here E1 and E2
    // denote the corresponding Hamilton coefficients for the given Delta J.
    // The returned value, E2 / (E1 + E2), is therefore the fraction of the
    // dipole component.
    constexpr double dipoleFractionFromJ(double lowerJ, double upperJ)
    {
        const double j = lowerJ;
        const double deltaJ = upperJ - lowerJ;

        double E1 = 0.0;
        double E2 = 0.0;

        if (deltaJ == 1)  // 1
        {
            E1 = 0.1 * 3.0 * j * (6.0 * j + 7.0) / ((j + 1.0) * (2.0 * j + 1.0));
            E2 = 0.1 * (2.0 * j + 5.0) * (j + 2.0) / ((j + 1.0) * (2.0 * j + 1.0));
        }
        else if (deltaJ == 0)  // 0
        {
            E1 = 0.1 * 3.0 * (2.0 * j * j + 2.0 * j + 1.0) / (j * (j + 1.0));
            E2 = 0.1 * (2.0 * j - 1.0) * (2.0 * j + 3.0) / (j * (j + 1.0));
        }
        else if (deltaJ == -1)  // -1
        {
            E1 = 0.1 * 3.0 * (j + 1.0) * (6.0 * j - 1.0) / (j * (2.0 * j + 1.0));
            E2 = 0.1 * (2.0 * j - 3.0) * (j - 1.0) / (j * (2.0 * j + 1.0));
        }
        else
        {
            E1 = 1.0;
            E2 = 0.0;
        }

        double sum = E1 + E2;
        if (sum <= 0.0) throw FATALERROR("Invalid monopole/dipole weights");

        double f = E2 / sum;
        if (f < 0.0 || f > 1.0) throw FATALERROR("Invalid dipole fraction");

        return f;
    }

    // resource data for resonant-scattering branching probabilities
    struct BranchRecord
    {
        BranchRecord(const Array& a) : Z(a[0]), N(a[1]), upperIndex(a[2]), lowerIndex(a[3]), prob(a[4]) {}

        int Z;           // atomic number
        int N;           // number of electrons
        int upperIndex;  // index of the absorbed transition
        int lowerIndex;  // index of the emitted transition after branching
        double prob;     // branching probability from the upper transition to the lower transition
    };

    // This function loads data from a resource file, only keeping the required data for the present ions.
    // The data is loaded into a vector of structs of type S that can be constructed from an array with C elements,
    // i.e. C columns.
    // The first two columns of the data must always be the ion parameters Z and N.
    // The function uses an set of unique ion indices to quickly check if an ion is present.
    // These indices must be calculated from the AtomUtils::ionIndex() function.
    template<class S, int C>
    vector<S> loadPresent(SimulationItem* item, string filename, string description,
                          const std::unordered_set<int>& ionSet)
    {
        vector<S> result;
        TextInFile infile(item, filename, description, true);
        infile.addColumn("Z");
        infile.addColumn("N");
        for (int i = 2; i < C; i++) infile.addColumn(string());

        Array row;
        while (infile.readRow(row))
        {
            int Z = row[0];
            int N = row[1];
            int index = AtomUtils::ionIndex(Z, N);

            // only keep ions that are present
            if (ionSet.count(index)) result.emplace_back(row);
        }
        return result;
    }

    // return the resource filename for radiative recombination branching probabilities with a given number of electrons
    string branchRrFilename(int N)
    {
        return "Ionic_RR_N" + std::to_string(N) + ".stab";
    }
}

////////////////////////////////////////////////////////////////////

XRayIonicGasResources::PhotoAbsorbRecord::PhotoAbsorbRecord(const Array& a)
    : Z(a[0]), N(a[1]), n(a[2]), l(a[3]), Eth(a[4]), E0(a[5]), sigma0(a[6]), ya(a[7]), P(a[8]), yw(a[9])
{}

////////////////////////////////////////////////////////////////////

XRayIonicGasResources::FluorescenceRecord::FluorescenceRecord(const Array& a)
    : Z(a[0]), N(a[1]), n(a[2]), l(a[3]), omega(a[4]), E(a[5]), W(a[6])
{}

////////////////////////////////////////////////////////////////////

XRayIonicGasResources::LineRecord::LineRecord(const Array& a)
    : Z(a[0]), N(a[1]), lineIndex(a[2]), lowerJ(a[3]), upperJ(a[4]), lam(a[5]), A(a[6]), lamGamma(a[7])
{}

////////////////////////////////////////////////////////////////////

XRayIonicGasResources::XRayIonicGasResources(SimulationItem* item, const vector<string>& ionNames,
                                             XRayIonicGasMix::ElectronScattering electronScattering,
                                             bool resonantScattering)
    : _hasElectronScattering(electronScattering != XRayIonicGasMix::ElectronScattering::None),
      _hasResonantScattering(resonantScattering)
{
    // ------------ parse the ions ------------

    // store the ions in the order of the list, and gather all unique ion indices and numbers of electrons
    std::unordered_map<int, int> listIndexForIon;  // index in the list for each ion index
    std::set<int> usedN;
    for (const string& ionName : ionNames)
    {
        auto [Z, N] = AtomUtils::parseIon(ionName);
        int index = AtomUtils::ionIndex(Z, N);
        if (!listIndexForIon.emplace(index, _ionv.size()).second)
            throw FATALERROR("Ion " + ionName + " occurs more than once in the list of ions");
        _ionv.push_back({Z, N});
        usedN.insert(N);
    }
    std::unordered_set<int> ionSet;
    for (const auto& pair : listIndexForIon) ionSet.insert(pair.first);
    auto listIndex = [&listIndexForIon](int Z, int N) { return listIndexForIon.at(AtomUtils::ionIndex(Z, N)); };

    // ------------ create helpers ------------

    // create the scattering helper depending on the user-configured implementation type
    using namespace ElectronScatteringHelper;
    switch (electronScattering)
    {
        case XRayIonicGasMix::ElectronScattering::None: _com = new NoScatteringHelper(item); break;
        case XRayIonicGasMix::ElectronScattering::Free: _com = new FreeComptonHelper(item); break;
        case XRayIonicGasMix::ElectronScattering::FreeWithPolarization:
            _com = new FreeComptonWithPolarizationHelper(item);
            break;
        case XRayIonicGasMix::ElectronScattering::FreeBound: _com = new FreeBoundComptonHelper(item); break;
    }

    if (resonantScattering)
    {
        _dpf = new DipolePhaseFunction();
        _dpf->initialize(item->find<Random>(), true);
    }

    // ------------ load required resources (listed ions only) ------------

    // photo-absorption data
    _photoAbsorbv = loadPresent<PhotoAbsorbRecord, 10>(item, "Ionic_PA.txt", "photo-absorption data", ionSet);
    for (auto& pa : _photoAbsorbv) pa.ionIndex = listIndex(pa.Z, pa.N);

    // fluorescence data
    _fluorescencev = loadPresent<FluorescenceRecord, 7>(item, "Ionic_FL.txt", "fluorescence data", ionSet);

    // generic line data (recombination and resonant scattering) of the listed ions; also load the lines of the
    // He-like ion of each listed Li-like ion, even if the He-like ion itself is not listed, and keep only the
    // wavelength of its z line (lineIndex 0) for the Li-like inner-shell channel (see below)
    std::unordered_set<int> lineIonSet = ionSet;
    for (const auto& ion : _ionv)
        if (ion.N == 3) lineIonSet.insert(AtomUtils::ionIndex(ion.Z, 2));
    std::unordered_map<int, double> zLambdaForZ;  // wavelength of the He-like z line for each atomic number
    for (auto& line : loadPresent<LineRecord, 8>(item, "Ionic_LN.txt", "resonant line data", lineIonSet))
    {
        if (line.N == 2 && line.lineIndex == 0) zLambdaForZ.emplace(line.Z, line.lam);
        if (ionSet.count(AtomUtils::ionIndex(line.Z, line.N)))
        {
            line.ionIndex = listIndex(line.Z, line.N);
            _linev.push_back(line);
        }
    }

    // yields for recombination for each value of N
    for (int N : usedN)
    {
        string rrFilename = branchRrFilename(N);
        if (FilePaths::hasResource(rrFilename))
            _recoTables.emplace(N, StoredTable<3>(item, rrFilename, "Z(1),Index(1),T(K)", "Y(1)"));
    }
    if (_recoTables.empty()) item->find<Log>()->warning("No recombination resources found");

    // ------------ preprocess resources ------------

    // Recombination lines are modelled as scattering following an inner-shell photo-absorption (n,l)=(1,0),
    // the same as fluorescence; because their yields depend on the temperature, they are added to the
    // fluorescence transitions by the XRayIonicGasTable class, but verify here that the yields are available
    for (const auto& line : _linev)
    {
        if (!_recoTables.count(line.N))
            throw FATALERROR("No recombination resource loaded for N=" + std::to_string(line.N));
    }

    // Li-like -> He-like z
    // K-shell photo-absorption by a Li-like ion leaves a He-like ion in the upper level of the z line with
    // probability 3/4; model this as a fluorescence transition of the Li-like ion at the wavelength of the z line,
    // which is filed under the He-like ion (N=2, lineIndex 0) in the line data
    for (const auto& ion : _ionv)
    {
        if (ion.N != 3) continue;
        auto it = zLambdaForZ.find(ion.Z);
        if (it == zLambdaForZ.end())
            throw FATALERROR("No He-like z line found in the line data for Z=" + std::to_string(ion.Z));

        constexpr double omega = 0.75;  // inner-shell ionisation of Li-like populates upper level of z with 3/4
        Array params = {static_cast<double>(ion.Z), 3., 1., 0., omega, wavelengthToFromEnergy(it->second), 0.};
        _fluorescencev.emplace_back(params);
    }

    // Resonant scattering
    // Calculate the total branching probability for each resonant transition, i.e. the probability that a new
    // photon will be emitted after a 'resonant absorption' event. This value can be lower than 1 because
    // low-energy photons are ignored and thus not re-emitted. Also store the dipole fraction and the normalized
    // cumulative branching probabilities, which determine the branch to scatter to.
    if (resonantScattering)
    {
        auto branchv = loadPresent<BranchRecord, 5>(item, "Ionic_BR.txt", "resonant branching probabilities", ionSet);

        for (auto& line : _linev)
        {
            int upper = line.lineIndex;
            Array scatProb(0., upper + 1);  // can only decay to lower index
            for (const auto& bra : branchv)
            {
                if (bra.Z == line.Z && bra.N == line.N && bra.upperIndex == upper)
                {
                    if (bra.lowerIndex < 0 || bra.lowerIndex > upper)
                        throw FATALERROR("Invalid resonant branching record for Z=" + std::to_string(bra.Z)
                                         + ", N=" + std::to_string(bra.N));
                    line.scatterProb += bra.prob;
                    scatProb[bra.lowerIndex] = bra.prob;
                }
            }
            NR::cdf(line.cumBranchingv, scatProb);
            line.dipoleFraction = dipoleFractionFromJ(line.lowerJ, line.upperJ);
        }
    }

    // ------------ wavelength grid ------------

    // gather the wavelength points of the internal grid that do not depend on the temperature, within the relevant
    // wavelength range (intersection of simulation range and nonzero range):
    //  - a fine grid in log space that provides sufficient resolution for most applications
    //  - all specific wavelengths mentioned in the configuration of the simulation (grids, normalizations, ...)
    //    ensuring that the cross sections are calculated at exactly these wavelengths
    //  - the fluorescence emission wavelengths
    // the XRayIonicGasTable class adds the points that do depend on the temperature

    // get the relevant range (intersection of simulation range and nonzero range)
    auto config = item->find<Configuration>();
    _range = config->simulationWavelengthRange();
    _range.intersect(nonZeroRange());

    // add a fine grid in log space;
    // use integer multiples as logarithmic grid points so that the grid is stable for changing wavelength ranges
    constexpr double numPerDex = numWavelengthsPerDex;  // converted to double to avoid casting
    int minLambdaSerial = std::floor(numPerDex * log10(_range.min()));
    int maxLambdaSerial = std::ceil(numPerDex * log10(_range.max()));
    for (int k = minLambdaSerial; k <= maxLambdaSerial; k++) _baseLambdav.push_back(pow(10., k / numPerDex));

    // add the wavelengths mentioned in the configuration of the simulation
    for (double lambda : config->simulationWavelengths())
        if (_range.contains(lambda)) _baseLambdav.push_back(lambda);

    // add the fluorescence emission wavelengths
    for (const auto& fluo : _fluorescencev)
    {
        double lambda = wavelengthToFromEnergy(fluo.E);
        if (_range.contains(lambda)) _baseLambdav.push_back(lambda);
    }

    // add the outer wavelengths of our nonzero range, plus an extra just outside of that range,
    // so that there are always at least three points and thus two bins in the grid
    _baseLambdav.push_back(nonZeroRange().min());
    _baseLambdav.push_back(nonZeroRange().max());
    _baseLambdav.push_back(nonZeroRange().max() * 1.000001);  // this wavelength point is never actually used

    // sort the wavelengths and remove duplicates
    NR::unique(_baseLambdav);
}

////////////////////////////////////////////////////////////////////

XRayIonicGasResources::~XRayIonicGasResources()
{
    delete _com;
    delete _dpf;
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasTable::PhotoAbsorbParam::section(double E) const
{
    if (E < Eth || E >= maxPhotoAbsorbEnergy) return 0.;

    double x = E / E0;
    double y = x;
    double xm1 = x - 1.;
    double Q = 5.5 + l - 0.5 * P;
    double F = (xm1 * xm1 + yw * yw) * std::pow(y, -Q) * std::pow(1. + std::sqrt(y / ya), -P);
    return 1e-22 * sigma0 * F;  // from Mb to m2
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasTable::PhotoAbsorbParam::thermalSection(double E) const
{
    if (E <= Eth - 2. * Es) return 0.;
    if (E >= Eth + 2. * Es) return section(E);
    return sigmamax * (0.5 + 0.5 * std::erf((E - Eth) / Es));
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasTable::ResonantParam::section(double lambda) const
{
    return LyUtils::section(lambda, this->lambda, vth * M_SQRT2, A, a, g);
}

////////////////////////////////////////////////////////////////////

XRayIonicGasTable::XRayIonicGasTable(const XRayIonicGasResources* resources, double temperature)
    : _res(resources), _temperature(temperature)
{
    int numIons = _res->numIons();
    _ionv.resize(numIons);

    // calculate the thermal velocities for all atomic numbers
    _vthermv.resize(numAtoms);
    for (int Z = 1; Z <= numAtoms; Z++) _vthermv[Z - 1] = sqrt(Constants::k() * temperature / AtomUtils::mass(Z));

    // Photo-absorption
    // copy the parameters for each subshell, and calculate the parameters for the sigmoid function approximating
    // the convolution with a Gaussian at the threshold energy, i.e. the thermal energy dispersion at the threshold
    // energy and the intrinsic cross section at the threshold energy plus twice this energy dispersion
    int numPa = _res->_photoAbsorbv.size();
    _photoAbsorbv.resize(numPa);
    for (int p = 0; p != numPa; p++)
    {
        const auto& rec = _res->_photoAbsorbv[p];
        auto& pa = _photoAbsorbv[p];
        pa.ionIndex = rec.ionIndex;
        pa.l = rec.l;
        pa.Eth = rec.Eth;
        pa.E0 = rec.E0;
        pa.sigma0 = rec.sigma0;
        pa.ya = rec.ya;
        pa.P = rec.P;
        pa.yw = rec.yw;
        pa.Es = rec.Eth * vtherm(rec.Z) / Constants::c();
        pa.sigmamax = pa.section(rec.Eth + 2. * pa.Es);
        _ionv[rec.ionIndex].allPaIndices.push_back(p);
    }

    // Fluorescence and recombination
    // Recombination lines are modelled as scattering following an inner-shell photo-absorption (n,l)=(1,0).
    // This ignores the cascade and only models the transition back to the inner shell. Add these transitions,
    // with their yields at this temperature, to the fluorescence transitions listed in the resources.
    auto fluorescencev = _res->_fluorescencev;
    size_t numStaticFluo = fluorescencev.size();
    for (const auto& line : _res->_linev)
    {
        double omega =
            _res->_recoTables.at(line.N)(static_cast<double>(line.Z), static_cast<double>(line.lineIndex), temperature);
        if (omega == 0) continue;

        Array params = {static_cast<double>(line.Z),
                        static_cast<double>(line.N),
                        1.,
                        0.,
                        omega,
                        XRayIonicGasResources::wavelengthToFromEnergy(line.lam),
                        0.};
        fluorescencev.emplace_back(params);
    }

    // For each photo-absorption subshell, store the indices of the fluorescence transitions following it and the
    // normalized cumulative distribution of their yields. Because all of these transitions share the wavelength
    // dependence of the photo-absorption cross section, a transition can be selected from this distribution
    // after the subshell has been selected. Fluorescence transitions without a corresponding subshell can never
    // be triggered. Also store the indices of the subshells followed by fluorescence for each ion, and the
    // thermal velocity, wavelength, and width of each fluorescence transition.
    std::map<std::tuple<int, int, int, int>, int> paIndexForShell;
    for (int p = 0; p != numPa; p++)
    {
        const auto& rec = _res->_photoAbsorbv[p];
        paIndexForShell[std::make_tuple(rec.Z, rec.N, rec.n, rec.l)] = p;
    }
    int numFluo = fluorescencev.size();
    _fluorescencev.resize(numFluo);
    vector<vector<double>> yieldsv(numPa);
    for (int f = 0; f != numFluo; f++)
    {
        const auto& rec = fluorescencev[f];
        auto& fluo = _fluorescencev[f];
        fluo.vth = vtherm(rec.Z);
        fluo.lambda = XRayIonicGasResources::wavelengthToFromEnergy(rec.E);
        fluo.width = rec.W / 2.;  // convert from FWHM to HWHM

        auto it = paIndexForShell.find(std::make_tuple(rec.Z, rec.N, rec.n, rec.l));
        if (it == paIndexForShell.end()) continue;
        int p = it->second;
        _photoAbsorbv[p].fluoIndices.push_back(f);
        yieldsv[p].push_back(rec.omega);
    }
    for (int p = 0; p != numPa; p++)
    {
        auto& pa = _photoAbsorbv[p];
        if (pa.fluoIndices.empty()) continue;
        int n = yieldsv[p].size();
        pa.yieldSum = NR::cdf(pa.cumYieldv, n, [&yieldsv, p](int k) { return yieldsv[p][k]; });
        if (pa.yieldSum > 0.) _ionv[pa.ionIndex].paIndices.push_back(p);
    }

    // Resonant scattering
    // Store the parameters of each resonant transition, and the indices of the resonant transitions for each ion.
    if (_res->hasResonantScattering())
    {
        int numLine = _res->_linev.size();
        _resonantv.resize(numLine);
        for (int r = 0; r != numLine; r++)
        {
            const auto& rec = _res->_linev[r];
            auto& res = _resonantv[r];
            res.ionIndex = rec.ionIndex;
            res.lineIndex = rec.lineIndex;
            res.vth = vtherm(rec.Z);
            res.lambda = rec.lam;
            res.A = rec.A;
            res.g = (2.0 * rec.upperJ + 1.0) / (2.0 * rec.lowerJ + 1.0);
            res.a = voigtA(rec.lamGamma, res.vth);
            res.scatterProb = rec.scatterProb;
            res.dipoleFraction = rec.dipoleFraction;
            res.cumBranchingv = &rec.cumBranchingv;
            _ionv[rec.ionIndex].lineIndices.push_back(r);
        }
    }

    // Wavelength grid
    // Construct the internal wavelength grid from the temperature-independent points gathered by the resources,
    // adding the emission wavelengths of the recombination lines and 7 extra wavelength points around the
    // threshold energies for all subshells, placed at -2, -4/3, -2/3, 0, 2/3, 4/3, 2 times the thermal energy
    // dispersion.
    const Range& range = _res->_range;
    vector<double> lambdav = _res->_baseLambdav;
    for (int f = numStaticFluo; f < numFluo; f++)
    {
        double lambda = _fluorescencev[f].lambda;
        if (range.contains(lambda)) lambdav.push_back(lambda);
    }
    for (const auto& pa : _photoAbsorbv)
    {
        for (double delta : {-2., -4. / 3., -2. / 3., 0., 2. / 3., 4. / 3., 2.})
        {
            double lambda = XRayIonicGasResources::wavelengthToFromEnergy(pa.Eth + delta * pa.Es);
            if (range.contains(lambda)) lambdav.push_back(lambda);
        }
    }
    NR::unique(lambdav);
    int numLambda = lambdav.size();

    // store the sample points, and derive a wavelength grid that will be used for converting a wavelength to an
    // index in the above array; the grid points are shifted to the left of the actual sample points to approximate
    // rounding
    _sampleLambdav.resize(numLambda);
    _borderLambdav.resize(numLambda);
    _sampleLambdav[0] = _borderLambdav[0] = lambdav[0];
    for (int ell = 1; ell != numLambda; ell++)
    {
        _sampleLambdav[ell] = lambdav[ell];
        _borderLambdav[ell] = sqrt(lambdav[ell] * lambdav[ell - 1]);
    }

    // make room for the per-ion cross sections, which are calculated on request
    _ionAbsv.resize(numIons);
    _ionScav.resize(numIons);
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasTable::prepareIon(int i)
{
    if (!_ionAbsv[i].empty()) return;

    // calculate the absorption and scattering cross sections of the ion at every wavelength, accumulating the
    // absorbing part of each transition separately rather than subtracting scattering from extinction; to guarantee
    // that the cross sections are zero for wavelengths outside our range, leave the values for the first and the two
    // last wavelength points at zero
    const auto& ion = _ionv[i];
    int Z = _res->Z(i);
    int N = _res->N(i);
    int numLambda = _sampleLambdav.size();
    vector<float> absv(numLambda, 0.f);
    vector<float> scav(numLambda, 0.f);
    for (int ell = 1; ell < numLambda - 2; ell++)
    {
        double lambda = _sampleLambdav[ell];
        double E = XRayIonicGasResources::wavelengthToFromEnergy(lambda);
        double abs = 0.;
        double sca = 0.;

        // electron scattering
        if (_res->hasElectronScattering())
        {
            sca += _res->electronHelper()->sectionSca(lambda, Z, N);
        }

        // photo-absorption, possibly followed by fluorescence
        for (int p : ion.allPaIndices)
        {
            const auto& pa = _photoAbsorbv[p];
            double sigma = pa.thermalSection(E);
            abs += sigma * (1. - pa.yieldSum);
            sca += sigma * pa.yieldSum;
        }

        // resonant scattering
        for (int r : ion.lineIndices)
        {
            const auto& res = _resonantv[r];
            double sigma = res.section(lambda);
            abs += sigma * (1. - res.scatterProb);
            sca += sigma * res.scatterProb;
        }

        absv[ell] = abs;
        scav[ell] = sca;
    }
    _ionAbsv[i] = std::move(absv);
    _ionScav[i] = std::move(scav);
}

////////////////////////////////////////////////////////////////////

double XRayIonicGasTable::ionChannelSections(int i, double lambda, vector<double>& sigmav) const
{
    const auto& ion = _ionv[i];
    int numPa = ion.paIndices.size();
    int numLine = ion.lineIndices.size();
    int offset = _res->hasElectronScattering() ? 1 : 0;
    sigmav.resize(offset + numPa + numLine);

    // electron scattering
    if (offset) sigmav[0] = _res->electronHelper()->sectionSca(lambda, _res->Z(i), _res->N(i));

    // photo-absorption followed by fluorescence
    double E = XRayIonicGasResources::wavelengthToFromEnergy(lambda);
    for (int k = 0; k != numPa; k++)
    {
        const auto& pa = _photoAbsorbv[ion.paIndices[k]];
        sigmav[offset + k] = pa.thermalSection(E) * pa.yieldSum;
    }

    // resonant scattering
    offset += numPa;
    for (int k = 0; k != numLine; k++)
    {
        const auto& res = _resonantv[ion.lineIndices[k]];
        sigmav[offset + k] = res.section(lambda) * res.scatterProb;
    }

    double sum = 0.;
    for (double sigma : sigmav) sum += sigma;
    return sum;
}

////////////////////////////////////////////////////////////////////
