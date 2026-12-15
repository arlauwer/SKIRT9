
/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#include "XRayIonicGasMixFamily.hpp"
#include "FatalError.hpp"
#include "StringUtils.hpp"
#include "XRayIonicGasMix.hpp"
#include "XRayIonicGasResources.hpp"

////////////////////////////////////////////////////////////////////

XRayIonicGasMixFamily::~XRayIonicGasMixFamily()
{
    for (XRayIonicGasMix* mix : _mixes) delete mix;
}

////////////////////////////////////////////////////////////////////

void XRayIonicGasMixFamily::setupSelfBefore()
{
    MaterialMixFamily::setupSelfBefore();

    // parse the required ion names from the ions property
    string ionString = StringUtils::squeeze(ions());
    if (ionString.empty()) throw FATALERROR("No ions specified");
    _ionNames = StringUtils::split(ionString, ",");
    for (string& ionName : _ionNames) ionName = StringUtils::squeeze(ionName);

    // convert our enum to XRayIonicGasMix's enum
    switch (electronScattering())
    {
        case ElectronScattering::None: _boundElectrons = XRayIonicGasMix::ElectronScattering::None; break;
        case ElectronScattering::Free: _boundElectrons = XRayIonicGasMix::ElectronScattering::Free; break;
        case ElectronScattering::FreeWithPolarization:
            _boundElectrons = XRayIonicGasMix::ElectronScattering::FreeWithPolarization;
            break;
        case ElectronScattering::FreeBound: _boundElectrons = XRayIonicGasMix::ElectronScattering::FreeBound; break;
    }

    // load the resources for all listed ions, to be shared by all mixes
    _resources = std::make_shared<const XRayIonicGasResources>(this, _ionNames, _boundElectrons, resonantScattering());

    // create a default empty mix, with zero temperature and abundances
    Array parameters(0., _ionNames.size() + 1);
    mix(parameters);
}

////////////////////////////////////////////////////////////////////

XRayIonicGasMixFamily::Capabilities XRayIonicGasMixFamily::capabilities() const
{
    Capabilities capabilities;
    capabilities.materialType = MaterialType::Gas;
    capabilities.polarizedScattering =
        electronScattering() == ElectronScattering::FreeWithPolarization || resonantScattering();
    capabilities.resonantScattering = resonantScattering();
    capabilities.scatteringDispersion = true;
    capabilities.scatteringEmulatesSecondaryEmission = true;
    return capabilities;
}

////////////////////////////////////////////////////////////////////

vector<SnapshotParameter> XRayIonicGasMixFamily::parameterInfo() const
{
    vector<SnapshotParameter> descriptors;
    descriptors.push_back(SnapshotParameter::temperature());
    for (const string& ionName : _ionNames) descriptors.push_back(SnapshotParameter::custom(ionName));
    return descriptors;
}

////////////////////////////////////////////////////////////////////

const MaterialMix* XRayIonicGasMixFamily::mix(const Array& parameters)
{
    std::lock_guard<std::mutex> lock(_mutex);

    // return the existing mix with the same parameters, if any
    vector<double> key(begin(parameters), end(parameters));
    auto it = _mixesByParameters.find(key);
    if (it != _mixesByParameters.end()) return it->second;

    // split the parameters in the temperature and the abundances
    double T = parameters[0];
    vector<double> abundances(begin(parameters) + 1, end(parameters));

    // determine the temperature of the table for this temperature: the center of the temperature bin
    // or, if the bin width is zero or the temperature is not positive, the temperature itself
    double tableT = T;
    double binWidth = temperatureBinWidth();
    if (binWidth > 0. && T > 0.) tableT = pow(10., std::round(log10(T) / binWidth) * binWidth);

    // get the table for this temperature, creating it if needed
    auto& table = _tables[tableT];
    if (!table) table = std::make_shared<XRayIonicGasTable>(_resources.get(), tableT);

    // create a new mix
    auto mix =
        new XRayIonicGasMix(this, ions(), abundances, T, _boundElectrons, resonantScattering(), _resources, table);
    _mixes.push_back(mix);
    _mixesByParameters.emplace(std::move(key), mix);
    return mix;
}

////////////////////////////////////////////////////////////////////

const MaterialMix* XRayIonicGasMixFamily::mix()
{
    // the default mix is created during setup; the capabilities() function does not need it
    if (_mixes.empty()) throw FATALERROR("The default mix of an XRayIonicGasMixFamily is requested before setup");
    return _mixes[0];
}

////////////////////////////////////////////////////////////////////
