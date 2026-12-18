#include "crystalmodel.h"

#include <algorithm>
#include <iostream>
#include <set>
#include <utility>

using namespace crystal;

bool checkComponentDimensions()
{
    const std::vector<std::vector<AtomImage>> adjacency{
        {{1, {1, 0, 0}}},
        {{0, {-1, 0, 0}}},
        {{2, {1, 1, 0}}, {2, {-1, -1, 0}}, {2, {2, 2, 0}}, {2, {-2, -2, 0}}},
        {{3, {1, 0, 1}}, {3, {-1, 0, -1}}, {3, {0, 1, 1}}, {3, {0, -1, -1}},
         {3, {1, 1, 2}}, {3, {-1, -1, -2}}},
        {{4, {1, 0, 0}}, {4, {-1, 0, 0}}, {4, {0, 1, 0}}, {4, {0, -1, 0}},
         {4, {0, 0, 1}}, {4, {0, 0, -1}}},
        {}
    };
    const auto components = periodicComponents(adjacency);
    if (components.size() != 5 || components.front().siteCount != 2) {
        return false;
    }
    for (std::size_t index = 0; index < 4; ++index) {
        if (components[index].dimension != static_cast<int>(index)) {
            return false;
        }
    }
    return components.back().dimension == 0 && components.back().siteCount == 1;
}

bool isSimpleCycle(const CrystalModel &model, const std::vector<AtomImage> &ring)
{
    for (std::size_t index = 0; index < ring.size(); ++index) {
        const auto &source = ring[index];
        auto target = ring[(index + 1) % ring.size()];
        for (std::size_t axis = 0; axis < target.cell.size(); ++axis) {
            target.cell[axis] -= source.cell[axis];
        }
        const auto &edges = model.neighbors(source.site);
        if (std::find(edges.begin(), edges.end(), target) == edges.end()
            || std::find(ring.begin(), ring.begin() + index, source) != ring.begin() + index) {
            return false;
        }
    }
    return true;
}

bool checkRing(const CrystalModel &model, AtomImage origin, int expectedSize, std::size_t expectedCount)
{
    const auto seed = model.shortestRing(origin, 12);
    if (seed.size() != static_cast<std::size_t>(expectedSize) || !(seed.front() == origin)
        || model.shortestRing(origin, expectedSize) != seed
        || !model.equivalentShortestRings(origin, expectedSize - 1).empty()) {
        return false;
    }
    const auto rings = model.equivalentShortestRings(origin, 12);
    if (rings.size() != expectedCount) {
        return false;
    }
    std::set<std::vector<AtomImage>> traversals;
    for (auto ring : rings) {
        if (ring.size() != seed.size() || !(ring.front() == origin) || !isSimpleCycle(model, ring)
            || !traversals.insert(ring).second) {
            return false;
        }
        std::reverse(ring.begin() + 1, ring.end());
        if (!traversals.insert(ring).second) {
            return false;
        }
    }
    return traversals.count(seed) == 1;
}

bool checkFamilies(const CrystalModel &model, AtomImage origin, int size, std::vector<std::size_t> expected)
{
    auto families = model.shortestRingFamilies(origin, 12);
    std::vector<std::size_t> counts;
    std::set<Ring> unique;
    for (const auto &family : families) {
        counts.push_back(family.size());
        for (const auto &ring : family) {
            if (static_cast<int>(ring.size()) != size || !(ring.front() == origin)
                || !(ring[1] < ring.back()) || !isSimpleCycle(model, ring) || !unique.insert(ring).second) {
                return false;
            }
        }
    }
    std::sort(counts.begin(), counts.end());
    return counts == expected && model.shortestRingFamilies(origin, size - 1).empty();
}

bool checkStructure(Structure structure, const std::vector<std::size_t> &expectedShells)
{
    const CrystalModel model(structure);
    if (model.sites().size() != 8) {
        return false;
    }
    for (std::size_t site = 0; site < model.sites().size(); ++site) {
        if (model.neighbors(site).size() != expectedShells.front()
            || model.coordinationShells({site, {}}, 3) != expectedShells
            || model.coordinationShells({site, {2, -1, 3}}, 3) != expectedShells) {
            return false;
        }
        for (const AtomImage &neighbor : model.neighbors(site)) {
            const AtomImage reverse{site, {-neighbor.cell[0], -neighbor.cell[1], -neighbor.cell[2]}};
            const auto &edges = model.neighbors(neighbor.site);
            if (std::find(edges.begin(), edges.end(), reverse) == edges.end()) {
                return false;
            }
            if (structure == Structure::RockSalt
                && model.sites()[site].atomicNumber == model.sites()[neighbor.site].atomicNumber) {
                return false;
            }
        }
    }
    return model.coordinationShells({0, {}}, 0).empty();
}

int main()
{
    const CrystalModel oxygen(UnitCell({10, 10, 10}, {90, 90, 90}),
        {{8, {.94, .5, .5}, "O", "O1"}, {8, {.06, .5, .5}, "O", "O2"},
         {2, {.5, .5, .5}, "He", "He1"}});
    const auto molecules = oxygen.periodicComponents();
    const auto molecule = oxygen.neighborhood({0, {}}, 6, 1000);
    if (molecules.size() != 2 || molecules[0].formula != "O2" || molecules[1].formula != "He"
        || molecules[0].dimension != 0 || molecule.layerEnds != std::vector<std::size_t>{1, 2}
        || !(molecule.atoms[1] == AtomImage{1, {1, 0, 0}})) {
        std::cerr << "Incorrect finite composition or cross-cell traversal\n";
        return 1;
    }
    const CrystalModel salt(Structure::RockSalt);
    const auto clipped = salt.neighborhood({0, {}}, 6, 8);
    if (salt.periodicComponents()[0].formula != "NaCl" || !clipped.atomLimitReached
        || clipped.layerEnds != std::vector<std::size_t>{1, 7} || clipped.atoms.size() != 7) {
        std::cerr << "Incorrect periodic formula or partial BFS shell\n";
        return 1;
    }
    if (!checkComponentDimensions()) {
        std::cerr << "Unexpected dimensions for periodic test graphs\n";
        return 1;
    }
    if (!checkStructure(Structure::Diamond, {4, 12, 24})) {
        std::cerr << "Unexpected diamond graph or coordination sequence\n";
        return 1;
    }
    if (!checkStructure(Structure::RockSalt, {6, 18, 38})) {
        std::cerr << "Unexpected rock-salt graph or coordination sequence\n";
        return 1;
    }
    for (const auto &example : {std::pair{Structure::Diamond, 6}, std::pair{Structure::RockSalt, 4}}) {
        const CrystalModel model(example.first);
        const auto components = model.periodicComponents();
        if (components.size() != 1 || components.front().dimension != 3
            || components.front().siteCount != model.sites().size()) {
            std::cerr << "Expected a three-dimensional framework\n";
            return 1;
        }
        for (std::size_t site = 0; site < model.sites().size(); ++site) {
            if (!checkFamilies(model, {site, {-2, 1, 3}}, example.second, {12})
                || !checkRing(model, {site, {}}, example.second, 12)
                || !checkRing(model, {site, {-2, 1, 3}}, example.second, 12)) {
                std::cerr << "Unexpected shortest ring through site " << site << '\n';
                return 1;
            }
        }
    }
    // With translations alone a square can place each of its four corners on
    // the chosen image. Squares in the two other planes are separate orbits.
    CrystalModel p1(UnitCell({1.5, 1.5, 1.5}, {90, 90, 90}), {{6, {}, "C", "C1"}});
    if (!checkRing(p1, {0, {3, -2, 4}}, 4, 4) || !checkFamilies(p1, {0, {3, -2, 4}}, 4, {4, 4, 4})) {
        std::cerr << "Incorrect P1 ring translations\n";
        return 1;
    }
    p1.setBondTypeEnabled(0, false);
    if (!checkFamilies(p1, {0, {}}, 4, {4})) {
        std::cerr << "Expected only in-plane rings after disabling one axis\n";
        return 1;
    }
    p1.setBondTypeEnabled(1, false);
    if (!p1.shortestRingFamilies({0, {}}, 12).empty()) {
        std::cerr << "Found rings in a chain\n";
        return 1;
    }
    // The origin (site 0) has just two neighbors. Two distinct paths of equal
    // length connect that same pair, so storing one BFS parent loses a ring.
    CrystalModel tied(UnitCell({10, 10, 10}, {90, 90, 90}),
        {{6, {.5, .5, .62}, "C", "origin"}, {6, {.4, .5, .5}, "C", "left"},
         {6, {.6, .5, .5}, "C", "right"}, {6, {.5, .604, .44}, "C", "upper"},
         {6, {.5, .396, .44}, "C", "lower"}});
    if (!checkFamilies(tied, {0, {}}, 4, {1, 1})) {
        std::cerr << "Missing tied shortest paths between the same neighbors\n";
        return 1;
    }
}
