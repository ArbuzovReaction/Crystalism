#pragma once

#include <array>
#include <cstddef>
#include <map>
#include <string>
#include <utility>
#include <vector>

namespace crystal {

using CellOffset = std::array<int, 3>;
using Coordinates = std::array<double, 3>;
enum class Structure { Diamond, RockSalt };

double covalentRadius(int atomicNumber);
inline constexpr double defaultBondRatio = 1.25;
inline constexpr double automaticBondRatio = 1.10;

struct SymmetryOperation {
    std::array<CellOffset, 3> rotation;
    Coordinates translation;
};

class UnitCell {
public:
    UnitCell(Coordinates lengths, Coordinates angles);

    const Coordinates &lengths() const;
    const Coordinates &angles() const;
    const Coordinates &reciprocalLengths() const;
    Coordinates cartesian(const Coordinates &fractional) const;

private:
    Coordinates lengths_;
    Coordinates angles_;
    Coordinates reciprocalLengths_;
    std::array<Coordinates, 3> basis_;
};

struct AtomSite {
    int atomicNumber;
    Coordinates fractional;
    std::string symbol;
    std::string label;
    double occupancy = 1.0;
    std::string typeSymbol; // Original CIF species, including an explicit charge if supplied.
};

struct AtomImage {
    std::size_t site;
    CellOffset cell{};

    bool operator==(const AtomImage &other) const;
    bool operator<(const AtomImage &other) const;
};

using Ring = std::vector<AtomImage>;
using RingFamily = std::vector<Ring>;

struct PeriodicComponent {
    std::size_t siteCount = 0;
    int dimension = 0;
    std::vector<std::size_t> sites;
    std::string formula;
};

struct Neighborhood {
    std::vector<AtomImage> atoms;
    std::vector<std::size_t> layerEnds; // Exclusive end of each complete shell, including shell zero.
    bool atomLimitReached = false;
};

struct BondType {
    std::size_t source;
    AtomImage target;
    double distance;
    std::size_t multiplicity;
    bool enabledByDefault = true;
    bool extendedRange = false;
};

struct FreeCoordinate {
    std::size_t axis;
    Coordinates direction;
};

std::vector<PeriodicComponent> periodicComponents(const std::vector<std::vector<AtomImage>> &adjacency);

class CrystalModel {
public:
    explicit CrystalModel(Structure structure);
    CrystalModel(UnitCell cell, std::vector<AtomSite> sites,
                 const std::vector<SymmetryOperation> &symmetry = {}, double bondRatio = defaultBondRatio);
    CrystalModel withBondRatio(double ratio) const;
    double bondRatio(std::size_t type) const;

    const UnitCell &cell() const;
    const std::vector<AtomSite> &sites() const;
    const std::vector<AtomImage> &neighbors(std::size_t site) const;
    const std::vector<std::size_t> &atomTypeRepresentatives() const;
    std::size_t atomType(std::size_t site) const;
    const std::vector<BondType> &bondTypes() const;
    bool bondTypeEnabled(std::size_t type) const;
    std::vector<FreeCoordinate> freeCoordinates(std::size_t site) const;
    CellOffset moveOrbit(std::size_t site, const Coordinates &parameterChanges);
    std::string reducedFormula() const;
    void setBondTypeEnabled(std::size_t type, bool enabled);
    void setBondFilterActive(bool active);
    std::vector<std::size_t> coordinationShells(AtomImage origin, int maxShell) const;
    Neighborhood neighborhood(AtomImage origin, int maxDepth, std::size_t atomLimit) const;
    std::vector<AtomImage> shortestRing(AtomImage origin, int maxRingSize) const;
    std::vector<std::vector<AtomImage>> equivalentShortestRings(AtomImage origin, int maxRingSize) const;
    std::vector<RingFamily> shortestRingFamilies(AtomImage origin, int maxRingSize) const;
    std::vector<PeriodicComponent> periodicComponents() const;

private:
    struct SiteMapping {
        std::array<CellOffset, 3> rotation;
        std::vector<AtomImage> images; // Images of the sites in cell (0, 0, 0).
        AtomImage apply(AtomImage atom) const;
    };
    void buildAdjacency(double fixedCutoff);
    void classifyTypes(const std::vector<SymmetryOperation> &symmetry);
    void classifyBonds();
    void initializeBondSelection();
    void rebuildActiveAdjacency();
    RingFamily equivalentRings(AtomImage origin, const Ring &seed) const;

    UnitCell cell_;
    std::vector<AtomSite> sites_;
    std::vector<SiteMapping> symmetryMappings_;
    std::vector<std::size_t> atomTypeBySite_;
    std::vector<std::size_t> atomTypeRepresentatives_;
    std::vector<BondType> bondTypes_;
    std::vector<std::vector<std::pair<std::size_t, AtomImage>>> bondsByType_;
    std::vector<bool> bondTypeEnabled_;
    double candidateRatio_ = defaultBondRatio;
    std::map<std::pair<std::size_t, AtomImage>, bool> bondOverrides_;
    bool bondFilterActive_ = true;
    std::vector<std::vector<AtomImage>> adjacency_;
};

}
