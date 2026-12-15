
/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef XRAYIONICGASMIXFAMILY_HPP
#define XRAYIONICGASMIXFAMILY_HPP

#include "MaterialMixFamily.hpp"
#include "XRayIonicGasMix.hpp"
#include <map>
#include <mutex>

//////////////////////////////////////////////////////////////////////

/** The XRayIonicGasMixFamily class represents a family of XRayIonicGasMix instances that
    describe the gas in the spatial cells of an imported medium. This way the ion abundances and
    the temperature can vary across cells. The family defines a few properties that are shared by
    all mixes across all cells: \em ions, \em electronScattering, and \em resonantScattering.
    These properties can be found in the XRayIonicGasMix class.

    The family imports the temperature of the gas, followed by the abundance of each ion. The \em
    ions property defines which ions must be imported. An ion can still have zero abundance in a
    given cell. As described in the XRayIonicGasMix class, that ion is then simply
    left out of the mix constructed for that cell.

    Cells with identical temperature and abundances share a single mix. The atomic data are loaded
    only once and shared by all mixes. In addition, all cells with a temperature in the same bin of
    width \em temperatureBinWidth (in dex, default 0.01) share the temperature-dependent data,
    which are calculated at the temperature of the bin center. The temperature used for the cross
    sections thus differs from the imported temperature by at most half the bin width, while the
    abundances are always used exactly. A larger bin width saves memory and setup time at the cost
    of accuracy, and a bin width of zero uses the exact imported temperatures. Refer to the section
    on abundances and temperature varying across space in the XRayIonicGasMix class for the effect
    of the bin width on the cross sections and on the memory usage. */
class XRayIonicGasMixFamily : public MaterialMixFamily
{
    ENUM_DEF(ElectronScattering, None, Free, FreeWithPolarization, FreeBound)
        ENUM_VAL(ElectronScattering, None, "ignore electrons")
        ENUM_VAL(ElectronScattering, Free, "use free-electron Compton scattering for all electrons")
        ENUM_VAL(ElectronScattering, FreeWithPolarization,
                 "use free-electron Compton scattering with support for polarization")
        ENUM_VAL(ElectronScattering, FreeBound, "use an interpolation of free- and bound-electron Compton scattering")
    ENUM_END()

    ITEM_CONCRETE(XRayIonicGasMixFamily, MaterialMixFamily,
                  "a family of X-ray ionic gas mixes with imported abundances and temperature")
        ATTRIBUTE_TYPE_INSERT(XRayIonicGasMixFamily, "GasMix")

        PROPERTY_STRING(ions, "the names of the ions for each element (e.g. H,He+,Li+1,..)")

        PROPERTY_ENUM(electronScattering, ElectronScattering, "the implementation of scattering by electrons")
        ATTRIBUTE_DEFAULT_VALUE(electronScattering, "Free")
        ATTRIBUTE_DISPLAYED_IF(electronScattering, "Level3")

        PROPERTY_BOOL(resonantScattering, "enable resonant line scattering for hydrogen- and helium-like ions")
        ATTRIBUTE_DEFAULT_VALUE(resonantScattering, "false")
        ATTRIBUTE_DISPLAYED_IF(resonantScattering, "Level2")
        ATTRIBUTE_RELEVANT_IF(resonantScattering, "Resonance")

        PROPERTY_DOUBLE(temperatureBinWidth, "the width of the temperature bins sharing cross sections (in dex)")
        ATTRIBUTE_MIN_VALUE(temperatureBinWidth, "[0")
        ATTRIBUTE_MAX_VALUE(temperatureBinWidth, "1]")
        ATTRIBUTE_DEFAULT_VALUE(temperatureBinWidth, "0.01")
        ATTRIBUTE_DISPLAYED_IF(temperatureBinWidth, "Level3")

    ITEM_END()

    //====================== Setup - Destruction =====================

public:
    /** The destructor destructs all the XRayIonicGasMix instances that have been created. */
    ~XRayIonicGasMixFamily() override;

    /** This function parses the user-configured ions, converts the electronScattering property,
        loads the resources for the ions, and adds a default mix. */
    void setupSelfBefore() override;

    //====================== Other functions ======================

public:
    /** This function returns the capabilities shared by all members of the family, derived from
        the properties of the family in the same way as the XRayIonicGasMix class derives them from
        its corresponding properties: a gas with scattering dispersion that emulates secondary
        emission, with polarized scattering if the \em electronScattering property is set to \c
        FreeWithPolarization or if the \em resonantScattering property is set to true, and with
        resonant scattering if the latter property is set to true. */
    Capabilities capabilities() const override;

    /** This function returns the number and type of parameters used by family. For this class,
        this is the temperature of the gas, followed by the relative abundances for the
        user-specified ions. */
    vector<SnapshotParameter> parameterInfo() const override;

    /** This function returns true, because every XRayIonicGasMix has the proton mass as its mass
        per entity, regardless of its temperature and abundances. */
    bool hasUniformMass() const override { return true; }

    /** This function returns (a pointer to) the XRayIonicGasMix corresponding to the given parameter
        values, creating it if no mix with the same parameter values exists. A new mix shares the
        table of its temperature bin, which is created if needed. The material mix family retains
        ownership of the returned material mix, and guarantees that it will not be destroyed until
        the family itself is destroyed.

        The number and type of parameters must match the information returned by the
        parameterInfo() function; if not the behavior is undefined. */
    const MaterialMix* mix(const Array& parameters) override;

    /** This function returns (a pointer to) the default XRayIonicGasMix, corresponding to
        the parameters all set to zero. The default mix is created during setup, so this function
        throws a fatal error if it is called before the family has been set up. */
    const MaterialMix* mix() override;

    //======================== Data Members ========================

private:
    vector<string> _ionNames;  // parsed ion names
    XRayIonicGasMix::ElectronScattering _boundElectrons{
        XRayIonicGasMix::ElectronScattering::None};  // converted electronScattering property

    std::shared_ptr<const XRayIonicGasResources> _resources;        // resources for all listed ions
    std::map<double, std::shared_ptr<XRayIonicGasTable>> _tables;   // tables indexed on table temperature
    vector<XRayIonicGasMix*> _mixes;                                // all stored mixes
    std::map<vector<double>, XRayIonicGasMix*> _mixesByParameters;  // stored mixes indexed on parameters
    std::mutex _mutex;                                              // guards the above when adding a mix
};

////////////////////////////////////////////////////////////////////

#endif
