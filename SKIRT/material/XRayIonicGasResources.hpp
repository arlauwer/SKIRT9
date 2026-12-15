/*//////////////////////////////////////////////////////////////////
////     The SKIRT project -- advanced radiative transfer       ////
////       © Astronomical Observatory, Ghent University         ////
///////////////////////////////////////////////////////////////// */

#ifndef XRAYIONICGASRESOURCES_HPP
#define XRAYIONICGASRESOURCES_HPP

#include "Constants.hpp"
#include "NR.hpp"
#include "StoredTable.hpp"
#include "XRayIonicGasMix.hpp"
#include <map>

class DipolePhaseFunction;
namespace ElectronScatteringHelper
{
    class Helper;
}
class XRayIonicGasTable;

////////////////////////////////////////////////////////////////////

/** The XRayIonicGasResources class holds the atomic data needed by the XRayIonicGasMix class for
    a given list of ions, i.e. the data that does not depend on the temperature or the abundances
    of the gas. It is not a simulation item; it is created by a standalone XRayIonicGasMix for its
    own use, or once by an XRayIonicGasMixFamily, which shares it between all its mixes.

    During construction, the class loads the photo-absorption, fluorescence, line, and branching
    resources for the specified ions, opens the recombination yield tables, and creates the
    electron scattering helper and the dipole phase function. It also gathers the wavelength
    points of the internal wavelength grid that do not depend on the temperature. The data that
    does depend on the temperature, including the cross sections of each ion on the internal
    wavelength grid, is calculated by the XRayIonicGasTable class, which refers to an instance of
    this class.

    An instance of this class is immutable after construction, and can thus be shared by any number
    of mixes and execution threads. */
class XRayIonicGasResources
{
public:
    /** The constructor loads the resources for the specified ions, given by name (e.g. "Fe+25"),
        and creates the helpers for the specified electron scattering implementation and, if \em
        resonantScattering is true, for resonant scattering. The simulation item is used to locate
        the resources, the random number generator, the configuration, and the log, and must be a
        part of the simulation hierarchy. */
    XRayIonicGasResources(SimulationItem* item, const vector<string>& ionNames,
                          XRayIonicGasMix::ElectronScattering electronScattering, bool resonantScattering);

    /** The destructor destroys the helpers created by the constructor. */
    ~XRayIonicGasResources();

    XRayIonicGasResources(const XRayIonicGasResources&) = delete;
    XRayIonicGasResources& operator=(const XRayIonicGasResources&) = delete;

    /** This function returns the number of ions handled by this instance, i.e. the number of names
        passed to the constructor. */
    int numIons() const { return _ionv.size(); }

    /** This function returns the atomic number of the ion with the specified index. */
    int Z(int i) const { return _ionv[i].Z; }

    /** This function returns the number of electrons of the ion with the specified index. */
    int N(int i) const { return _ionv[i].N; }

    /** This function returns true if electron scattering is enabled. */
    bool hasElectronScattering() const { return _hasElectronScattering; }

    /** This function returns true if resonant scattering is enabled. */
    bool hasResonantScattering() const { return _hasResonantScattering; }

    /** This function returns the electron scattering helper. */
    const ElectronScatteringHelper::Helper* electronHelper() const { return _com; }

    /** This function returns the dipole phase function for resonant scattering, or the null pointer
        if resonant scattering is disabled. */
    const DipolePhaseFunction* dipolePhaseFunction() const { return _dpf; }

    /** This function converts a photon energy in eV to a wavelength in m, or a wavelength in m to
        a photon energy in eV (the same conversion applies in both directions). */
    static constexpr double wavelengthToFromEnergy(double x)
    {
        constexpr double front = Constants::h() * Constants::c() / Constants::Qelectron();
        return front / x;
    }

    /** This function returns the wavelength range over which the cross sections may be nonzero,
        corresponding to photon energies from 4.3 eV to 500 keV. */
    static constexpr Range nonZeroRange() { return Range(wavelengthToFromEnergy(500e3), wavelengthToFromEnergy(4.3)); }

    //======================== Data Members ========================

private:
    friend class XRayIonicGasTable;

    // ion identification
    struct Ion
    {
        int Z;  // atomic number
        int N;  // number of electrons
    };

    // photo-absorption parameters for a subshell
    struct PhotoAbsorbRecord
    {
        explicit PhotoAbsorbRecord(const Array& a);

        int ionIndex{-1};  // index of the ion in the ion list
        int Z;             // atomic number
        int N;             // number of electrons
        int n;             // principal quantum number of the shell
        int l;             // orbital quantum number of the subshell
        double Eth;        // subshell ionization threshold energy (eV)
        double E0;         // fit parameter (eV)
        double sigma0;     // fit parameter (Mb = 10^-22 m^2)
        double ya;         // fit parameter (1)
        double P;          // fit parameter (1)
        double yw;         // fit parameter (1)
    };

    // fluorescence transition (also used for recombination lines)
    struct FluorescenceRecord
    {
        explicit FluorescenceRecord(const Array& a);

        int Z;         // atomic number
        int N;         // number of electrons
        int n;         // principal quantum number of the shell with the hole
        int l;         // orbital quantum number of the subshell with the hole
        double omega;  // fluorescence yield (1)
        double E;      // (central) energy of the emitted photon (eV)
        double W;      // FWHM of the Lorentz shape for the emitted photon (eV), or zero
    };

    // line transition (recombination and resonant scattering)
    struct LineRecord
    {
        explicit LineRecord(const Array& a);

        int ionIndex{-1};           // index of the ion in the ion list
        int Z;                      // atomic number
        int N;                      // number of electrons
        int lineIndex;              // line index used to identify this transition
        double lowerJ;              // total angular momentum of the lower level
        double upperJ;              // total angular momentum of the upper level
        double lam;                 // transition wavelength (m)
        double A;                   // Einstein A coefficient (1/s)
        double lamGamma;            // lambda times natural line width (m)
        double scatterProb{0.};     // total probability that resonant absorption leads to re-emission
        double dipoleFraction{0.};  // probability for the dipole phase function
        Array cumBranchingv;        // normalized cumulative branching probabilities to the lower transitions
    };

    bool _hasElectronScattering{false};
    bool _hasResonantScattering{false};

    vector<Ion> _ionv;
    vector<PhotoAbsorbRecord> _photoAbsorbv;    // all subshells of the ions in the list
    vector<FluorescenceRecord> _fluorescencev;  // fluorescence transitions and Li-like z lines
    vector<LineRecord> _linev;                  // lines of the ions in the list, sorted on Z, N, lineIndex
    std::map<int, StoredTable<3>> _recoTables;  // recombination yields, indexed on number of electrons

    // the relevant wavelength range and the wavelength points that do not depend on temperature
    Range _range;
    vector<double> _baseLambdav;

    // helpers
    ElectronScatteringHelper::Helper* _com{nullptr};
    DipolePhaseFunction* _dpf{nullptr};
};

////////////////////////////////////////////////////////////////////

/** The XRayIonicGasTable class holds the data needed by the XRayIonicGasMix class for a given set
    of ions, as described by an XRayIonicGasResources instance, at a given temperature. It is not a
    simulation item. A standalone XRayIonicGasMix creates a single instance for its own use, while
    an XRayIonicGasMixFamily creates an instance for each temperature bin and shares it between all
    mixes in that bin.

    The constructor calculates the temperature-dependent parameters of all transitions (thermal
    velocities, thermal smoothing of the photo-absorption thresholds, recombination yields, Voigt
    parameters) and builds the internal wavelength grid. The absorption and scattering cross
    sections of each ion on this grid, not weighted by abundance, are calculated only when first
    requested through the prepareIon() function, so that the memory usage is proportional to the
    number of ions that are actually present at this temperature. These per-ion cross sections are
    stored in single precision. The absorption cross section is accumulated from the absorbing
    parts of the individual transitions rather than obtained as the difference between extinction
    and scattering, so that it remains accurate where it is many orders of magnitude smaller than
    the scattering cross section, as in the core of a resonant line.

    The prepareIon() function must be called during setup only, from a single execution thread.
    All other functions are thread-safe and may be called during the simulation. */
class XRayIonicGasTable
{
public:
    /** The constructor calculates the temperature-dependent data for the specified resources and
        temperature. The resources must remain alive as long as this instance. */
    XRayIonicGasTable(const XRayIonicGasResources* resources, double temperature);

    /** This function returns the temperature for which this table has been calculated. */
    double temperature() const { return _temperature; }

    /** This function returns the resources for this table. */
    const XRayIonicGasResources* resources() const { return _res; }

    //============= Wavelength grid and cross sections =============

    /** This function returns the number of points in the internal wavelength grid. */
    int numLambda() const { return _sampleLambdav.size(); }

    /** This function returns the index of the point in the internal wavelength grid that is
        closest to the specified wavelength, or -1 if the wavelength is outside the grid. */
    int indexForLambda(double lambda) const { return NR::locateFail(_borderLambdav, lambda); }

    /** This function returns the wavelength of the point with the specified index in the internal
        wavelength grid. */
    double sampleLambda(int ell) const { return _sampleLambdav[ell]; }

    /** This function calculates the absorption and scattering cross sections of the ion with the
        specified index on the internal wavelength grid, if this has not yet been done. It must be
        called during setup only, from a single execution thread. */
    void prepareIon(int i);

    /** This function returns the absorption cross section of the ion with the specified index,
        not weighted by abundance, at each point of the internal wavelength grid. The function
        prepareIon() must have been called for the ion. */
    const vector<float>& ionAbs(int i) const { return _ionAbsv[i]; }

    /** This function returns the scattering cross section of the ion with the specified index, not
        weighted by abundance, at each point of the internal wavelength grid. The function
        prepareIon() must have been called for the ion. */
    const vector<float>& ionSca(int i) const { return _ionScav[i]; }

    /** This function calculates the scattering cross section, not weighted by abundance, of each
        scattering channel of the ion with the specified index at the specified wavelength. It
        stores the results in the \em sigmav argument, which is resized as needed, and returns
        their sum. The channels are ordered as follows: electron scattering (if enabled),
        photo-absorption followed by fluorescence for each subshell in the ion's \em paIndices
        list, and resonant scattering for each line in the ion's \em lineIndices list. */
    double ionChannelSections(int i, double lambda, vector<double>& sigmav) const;

    //============= Transition parameters =============

    /** This structure holds the photo-absorption parameters of a subshell, together with the
        thermal smoothing of its threshold and the fluorescence transitions following it. */
    struct PhotoAbsorbParam
    {
        // return photo-absorption cross section in m2 for given energy in eV,
        // without taking into account thermal dispersion
        double section(double E) const;

        // return photo-absorption cross section in m2 for given energy in eV,
        // approximating thermal dispersion by replacing the steep threshold transition by a sigmoid
        // error function with the parameters Es and sigmamax
        double thermalSection(double E) const;

        int ionIndex;   // index of the ion in the ion list
        int l;          // orbital quantum number of the subshell
        double Eth;     // subshell ionization threshold energy (eV)
        double E0;      // fit parameter (eV)
        double sigma0;  // fit parameter (Mb = 10^-22 m^2)
        double ya;      // fit parameter (1)
        double P;       // fit parameter (1)
        double yw;      // fit parameter (1)

        double Es{0.};        // thermal energy dispersion at the threshold energy (eV)
        double sigmamax{0.};  // cross section at the threshold energy plus 2*Es (m2)

        vector<int> fluoIndices;  // indices of the fluorescence transitions following photo-absorption by this subshell
        Array cumYieldv;          // normalized cumulative yields of these fluorescence transitions
        double yieldSum{0.};      // sum of the yields of these fluorescence transitions
    };

    /** This structure holds the parameters of a fluorescence or recombination transition. */
    struct FluorescenceParam
    {
        double vth;     // thermal velocity (m/s)
        double lambda;  // wavelength (m)
        double width;   // half width at half maximum of the Lorentz shape (eV), or zero
    };

    /** This structure holds the parameters of a resonant transition. */
    struct ResonantParam
    {
        // return the resonant absorption cross section in m2 for the given wavelength in m
        double section(double lambda) const;

        int ionIndex;                // index of the ion in the ion list
        int lineIndex;               // line index
        double vth;                  // thermal velocity (m/s)
        double lambda;               // wavelength (m)
        double A;                    // Einstein A coefficient (1/s)
        double g;                    // ratio of the statistical weights of the upper and lower levels (1)
        double a;                    // Voigt parameter
        double scatterProb;          // total probability that resonant absorption leads to re-emission
        double dipoleFraction;       // probability for the dipole phase function
        const Array* cumBranchingv;  // normalized cumulative branching (owned by the resources)
    };

    /** This function returns the number of fluorescence and recombination transitions. */
    int numFluorescence() const { return _fluorescencev.size(); }

    /** This function returns the number of resonant transitions; zero if resonant scattering is
        disabled. */
    int numResonant() const { return _resonantv.size(); }

    /** This function returns the parameters of the fluorescence transition with the specified
        index. */
    const FluorescenceParam& fluorescence(int f) const { return _fluorescencev[f]; }

    /** This function returns the parameters of the resonant transition with the specified index.
        */
    const ResonantParam& resonant(int r) const { return _resonantv[r]; }

    /** This function returns the parameters of the photo-absorption subshell with the specified
        index. */
    const PhotoAbsorbParam& photoAbsorb(int p) const { return _photoAbsorbv[p]; }

    /** This function returns the indices of the photo-absorption subshells of the ion with the
        specified index that are followed by fluorescence, in the order used by
        ionChannelSections(). */
    const vector<int>& paIndices(int i) const { return _ionv[i].paIndices; }

    /** This function returns the indices of the resonant transitions of the ion with the specified
        index, in the order used by ionChannelSections(). */
    const vector<int>& lineIndices(int i) const { return _ionv[i].lineIndices; }

    /** This function returns the thermal velocity of the atom with the specified atomic number. */
    double vtherm(int Z) const { return _vthermv[Z - 1]; }

    //======================== Data Members ========================

private:
    struct IonParam
    {
        vector<int> allPaIndices;  // indices of all photo-absorption subshells of this ion
        vector<int> paIndices;     // indices of the subshells of this ion followed by fluorescence
        vector<int> lineIndices;   // indices of the resonant transitions of this ion
    };

    const XRayIonicGasResources* _res;
    double _temperature;

    vector<double> _vthermv;  // indexed on Z-1
    vector<IonParam> _ionv;
    vector<PhotoAbsorbParam> _photoAbsorbv;
    vector<FluorescenceParam> _fluorescencev;
    vector<ResonantParam> _resonantv;

    // internal wavelength grid: the borders between the bins around each sample point, used to locate the nearest
    // sample point, and the sample points themselves
    Array _borderLambdav;
    Array _sampleLambdav;

    // per-ion cross sections on the internal wavelength grid (empty until prepared)
    vector<vector<float>> _ionAbsv;
    vector<vector<float>> _ionScav;
};

////////////////////////////////////////////////////////////////////

#endif
