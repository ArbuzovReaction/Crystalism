#include "cifimport.h"

#include <algorithm>
#include <cmath>
#include <iostream>
#include <stdexcept>
#include <string>

using namespace crystal;

namespace {

const std::string cubic = R"(data_example
_cell_length_a 5.640(2)
_cell_length_b 5.640
_cell_length_c 5.640
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
)";

const std::string atoms = R"(
loop_
_atom_site_label
_atom_site_type_symbol
_atom_site_fract_x
_atom_site_fract_y
_atom_site_fract_z
)";

void check(bool condition, const char *message)
{
    if (!condition) {
        throw std::runtime_error(message);
    }
}

void checkExplicitSymmetry()
{
    const auto imported = importCif(cubic + R"(
loop_
_symmetry_equiv_pos_site_id
_symmetry_equiv_pos_as_xyz
1 'x, y, z'
2 '-x, -y, -z'
)" + atoms + "O1 O -0.1250(5) 0.150 0.250\nSi1 Si 0 0 0\n");
    check(imported.operationCount == 2 && imported.model.sites().size() == 3,
          "Expected two general positions and one special position");
    const auto &sites = imported.model.sites();
    check(imported.model.atomTypeRepresentatives().size() == 2
          && imported.model.atomType(0) == imported.model.atomType(1)
          && imported.model.atomType(0) != imported.model.atomType(2), "Wrong atom symmetry orbits");
    check(std::any_of(sites.begin(), sites.end(), [](const AtomSite &site) {
        return site.symbol == "O" && std::abs(site.fractional[0] - .875) < 1e-10;
    }), "Failed to wrap negative fractional coordinate with uncertainty");
}

void checkOrbitEditing()
{
    const auto near = [](double a, double b) { return std::abs(a - b) < 1e-8; };
    auto mirror = importCif(cubic + "loop_\n_space_group_symop_operation_xyz\n'x,y,z'\n'y,x,z'\n"
                            + atoms + "C1 C .2 .2 .3\n");
    const auto plane = mirror.model.freeCoordinates(0);
    check(plane.size() == 2 && plane[0].axis == 1 && plane[0].direction == Coordinates{1, 1, 0}
          && plane[1].direction == Coordinates{0, 0, 1}, "Incorrect mirror-plane parameters");
    mirror.model.moveOrbit(0, {0, .13, 0});
    check(near(mirror.model.sites()[0].fractional[0], .33)
          && near(mirror.model.sites()[0].fractional[1], .33), "Coupled coordinates drifted");

    auto twofold = importCif(cubic + "loop_\n_space_group_symop_operation_xyz\n'x,y,z'\n'1/2-x,-y,z'\n"
                             + atoms + "C1 C .25 .5 .3\n");
    const auto axis = twofold.model.freeCoordinates(0);
    check(axis.size() == 1 && axis[0].direction == Coordinates{0, 0, 1}, "Missed shifted rotation axis");

    auto imported = importCif(cubic + "_space_group_IT_number 2\n" + atoms
                              + "C1 C .95 .5 .5\nHe1 He 0 0 0\n");
    auto &model = imported.model;
    const auto source = model.sites()[0].fractional[0] > .5 ? 0u : 1u;
    const auto target = 1u - source;
    check(model.freeCoordinates(source).size() == 3 && model.freeCoordinates(2).empty(),
          "Wrong inversion stabilizer");
    check(model.neighbors(source) == std::vector<AtomImage>{{target, {1, 0, 0}}}, "Invalid test bond");
    model.setBondTypeEnabled(0, false);
    check(model.moveOrbit(source, {.24, 0, 0}) == CellOffset{1, 0, 0}
          && model.neighbors(source).empty(), "Wrapped edit lost selection offset or recreated a filtered edge");
    model.setBondTypeEnabled(0, true);
    check(near(model.sites()[source].fractional[0], .19) && near(model.sites()[target].fractional[0], .81)
          && model.neighbors(source) == std::vector<AtomImage>{{target, {-1, 0, 0}}}
          && near(model.bondTypes()[0].distance, .38 * 5.64), "Incorrect geometry or bond after wrapping");
    bool rejected = false;
    try {
        model.moveOrbit(target, {.19, 0, 0});
    } catch (const std::domain_error &) {
        rejected = true;
    }
    check(rejected && near(model.sites()[target].fractional[0], .81), "Orbit collapse was not atomic");
    model.moveOrbit(target, {.24, 0, 0});
    check(near(model.sites()[source].fractional[0], .95)
          && model.neighbors(source) == std::vector<AtomImage>{{target, {1, 0, 0}}},
          "Edit from inversion mate failed to restore original periodic graph");
}

void checkEditedCif()
{
    auto imported = importCif(R"(data_edited
_cell_length_a 5.1
_cell_length_b 6.2
_cell_length_c 7.3
_cell_angle_alpha 81
_cell_angle_beta 98
_cell_angle_gamma 104
_space_group_IT_number 2
_space_group_name_H-M_alt 'P -1'
_space_group_name_Hall '-P 1 (3 0 0)'
loop_
_space_group_symop_operation_xyz
'x,y,z'
'1/2-x,-y,-z'
)" + atoms + "_atom_site_occupancy\n'Fe A' Fe3+ .25 .5 0 .75\nO1 O2- .96 .3 .4 1\n");
    imported.model.moveOrbit(1, {.1456789123456, -.09, 0});
    const auto text = exportCif(imported);
    const auto start = text.find("_atom_site_occupancy\n");
    check(start != std::string::npos && std::count(text.begin() + start, text.end(), '\n') == 3,
          "Expected exactly two asymmetric-unit rows");
    const auto restored = importCif(text);
    check(restored.model.cell().angles() == imported.model.cell().angles()
          && restored.model.cell().lengths() == imported.model.cell().lengths()
          && restored.inputOperations == imported.inputOperations && restored.declaredNumber == 2
          && restored.hermannMauguin == imported.hermannMauguin && restored.hall == imported.hall,
          "Edited CIF changed the cell or original space-group setting");
    check(restored.model.sites().size() == 3 && restored.model.sites()[0].occupancy == .75
          && restored.model.sites()[0].label == "Fe A" && restored.model.sites()[0].typeSymbol == "Fe3+",
          "Site information lost in edited CIF");
    for (std::size_t i = 0; i < 3; ++i) {
        for (int axis = 0; axis < 3; ++axis)
            check(std::abs(restored.model.sites()[i].fractional[axis] - imported.model.sites()[i].fractional[axis]) < 1e-13,
                  "Edited equivalent position did not round-trip");
    }
    auto p1 = importCif(cubic + "_space_group_IT_number 1\n" + atoms + "C1 C .2 0 0\nC2 C .8 0 0\n");
    check(importCif(exportCif(p1)).operationCount == 1, "Accidental higher symmetry replaced declared P1");
    p1.model.moveOrbit(0, {.6, 0, 0});
    bool rejected = false;
    try { exportCif(p1); } catch (const std::runtime_error &) { rejected = true; }
    check(rejected, "Saving overlapping independent sites would lose atoms");
}

void checkSpaceGroupFallbacks()
{
    for (const auto *tag : {"_space_group_name_H-M_alt 'F m -3 m'",
                            "_space_group_name_Hall '-F 4 2 3'",
                            "_space_group_IT_number 225"}) {
        const auto imported = importCif(cubic + tag + "\n" + atoms
            + "Na1 Na+ 0.5 0.5 0.5\nCl1 Cl- 0 0 0\n");
        const auto &model = imported.model;
        check(imported.operationCount == 192 && model.sites().size() == 8, "Failed to expand Fm-3m");
        check(model.coordinationShells({0, {}}, 3) == std::vector<std::size_t>{6, 18, 38},
              "Wrong rocksalt coordination shells");
        check(model.shortestRing({0, {}}, 12).size() == 4, "Expected a four-membered ring");
        const auto components = model.periodicComponents();
        check(components.size() == 1 && components[0].dimension == 3, "Expected a 3D framework");
        check(model.atomTypeRepresentatives().size() == 2 && model.bondTypes().size() == 2,
              "Expected one Na-Cl and one extended Na-Na orbit");
        for (std::size_t i = 0; i < model.bondTypes().size(); ++i) {
            const auto &bond = model.bondTypes()[i];
            const bool unlike = model.sites()[bond.source].symbol != model.sites()[bond.target.site].symbol;
            check(model.bondTypeEnabled(i) == unlike && bond.multiplicity == 24, "Incorrect rocksalt defaults");
        }
    }
}

void checkTypeFiltering()
{
    auto imported = importCif(R"(data_filter
_cell_length_a 1.5
_cell_length_b 1.5
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_name_H-M_alt 'P 1'
)" + atoms + "C1 C .15 .22 0\nC2 C .15 .22 .5\n");
    auto &model = imported.model;
    check(model.atomTypeRepresentatives().size() == 2 && model.bondTypes().size() == 4,
          "P1 must not merge equally long bonds or distinct positions");
    const auto &bonds = model.bondTypes();
    const auto found = std::find_if(bonds.begin(), bonds.end(), [](const BondType &bond) {
        return bond.source == 0 && bond.target.cell[0] != 0;
    });
    check(found != bonds.end(), "Missing across-cell bond type");
    const auto type = static_cast<std::size_t>(std::distance(bonds.begin(), found));
    check(model.shortestRing({0, {}}, 12).size() == 4, "Expected a square before filtering");
    model.setBondTypeEnabled(type, false);
    check(model.neighbors(0).size() == 2 && model.neighbors(1).size() == 4
          && model.coordinationShells({0, {}}, 1)[0] == 2 && model.shortestRing({0, {}}, 12).empty()
          && model.periodicComponents()[0].dimension == 1, "Filtering should change all graph algorithms");
    model.setBondFilterActive(false);
    check(model.neighbors(0).size() == 4 && model.periodicComponents()[0].dimension == 2,
          "Turning off bond display must restore the full graph");
    model.setBondFilterActive(true);
    check(model.neighbors(0).size() == 2, "Re-showing bonds must reapply saved choices");

    CrystalModel extended(UnitCell({1.75, 10, 10}, {90, 90, 90}), {{6, {}, "C", "C1"}});
    check(extended.bondTypes().size() == 1 && extended.neighbors(0).empty(), "Extended edge should be opt-in");
    extended.setBondTypeEnabled(0, true);
    auto narrow = extended.withBondRatio(1.10);
    check(narrow.bondTypes().empty(), "Narrowing cutoff left a long edge");
    check(narrow.withBondRatio(1.25).neighbors(0).size() == 2, "Re-expansion lost the periodic edge selection");
}

void checkBismuthCoordination()
{
    auto sample = importCif(R"(data_bgo
_cell_length_a 10.50640674
_cell_length_b 10.50640674
_cell_length_c 10.50640674
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 90
_space_group_IT_number 220
)" + atoms + "Ge1 Ge .75 .375 .5\nBi2 Bi .0848527 .5848527 .9151473\nO3 O .21085637 .57099589 .12523206\n");
    auto &model = sample.model;
    const auto bi = model.atomTypeRepresentatives().at(1);
    check(model.neighbors(bi).size() == 3, "Bi should start with three short Bi-O bonds");
    for (std::size_t i = 0; i < model.bondTypes().size(); ++i) {
        if (std::abs(model.bondRatio(i) - 1.204634) < 1e-5) {
            check(!model.bondTypeEnabled(i) && model.bondTypes()[i].multiplicity == 48, "Incorrect long Bi-O orbit");
            model.setBondTypeEnabled(i, true);
        }
    }
    check(model.neighbors(bi).size() == 6, "Sixfold Bi-O coordination not available");
    check(model.withBondRatio(1.20).neighbors(bi).size() == 3, "Cutoff should exclude longer Bi-O distances");
}

void checkNonOrthogonalCells()
{
    const auto layer = importCif(R"(data_notes
_description
;
Test a second data block and multiline text.
;
data_layer
_CELL_LENGTH_A 1.50
_cell_length_b 1.50
_cell_length_c 10
_cell_angle_alpha 90
_cell_angle_beta 90
_cell_angle_gamma 120
)" + atoms + "C1 C 0.12345 0.54321 0\n");
    const auto &model = layer.model;
    check(layer.blockName == "layer" && model.neighbors(0).size() == 6, "Expected six triangular net neighbors");
    check(std::abs(model.cell().cartesian({0, 1, 0})[0] + .75) < 1e-10, "Wrong angle transform");
    check(model.shortestRing({0, {}}, 12).size() == 3 && model.periodicComponents()[0].dimension == 2,
          "Expected triangular layers");

    const CrystalModel skew(UnitCell({2, 4.0001, 10}, {90, 90, 10}), {{6, {}, "C", "C1"}});
    const auto &neighbors = skew.neighbors(0);
    check(std::find(neighbors.begin(), neighbors.end(), AtomImage{0, {2, -1, 0}}) != neighbors.end(),
          "Missed a neighbor beyond the adjacent cells");
}

void checkBondDefaults()
{
    const std::string cell = "data_bonds\n_cell_length_a 10\n_cell_length_b 10\n_cell_length_c 10\n"
                             "_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 90\n";
    const std::string centers = "Na1 Na .2 .5 .5\nNa2 Na .2 .8 .5\nB1 B .45 .5 .5\n";
    auto borate = importCif(cell + atoms + centers + "O1 O .31 .5 .5\nO2 O .45 .64 .5\n"
                            "O3 O .45 .5 .64\nO4 O .2 .94 .5\n");
    auto &model = borate.model;
    const auto original = model.withBondRatio(1.10);
    for (std::size_t site = 0; site < model.sites().size(); ++site) {
        check(model.neighbors(site) == original.neighbors(site), "Extra candidates changed active borate neighbors");
    }
    int optional = 0;
    for (std::size_t i = 0; i < model.bondTypes().size(); ++i) {
        const auto &b = model.bondTypes()[i];
        if (model.bondRatio(i) > 1.10) {
            check(!model.bondTypeEnabled(i), "Long borate contact was automatically selected");
            continue;
        }
        const bool selected = b.source >= 3 || b.target.site >= 3;
        check(model.bondTypeEnabled(i) == selected && b.enabledByDefault == selected, "Wrong borate defaults");
        if (selected) continue;
        ++optional;
        const auto hasEdge = [&] {
            const auto &edges = model.neighbors(b.source);
            return std::find(edges.begin(), edges.end(), b.target) != edges.end();
        };
        check(!hasEdge(), "Unchecked contact present in graph");
        model.setBondTypeEnabled(i, true);
        check(hasEdge(), "Cannot restore optional contact");
        model.setBondTypeEnabled(i, false);
        model.setBondFilterActive(false);
        check(hasEdge(), "Master toggle did not restore original candidates");
        model.setBondFilterActive(true);
        check(!hasEdge(), "Master toggle lost user selection");
    }
    check(optional == 2, "Expected both Na-Na and Na-B candidates");
    const auto dry = importCif(cell + atoms + centers);
    check(dry.model.bondTypes().size() == 2 && dry.model.neighbors(0).size() == 2,
          "Metal/boride contacts suppressed without ligand evidence");
}

void checkRoundedSpecialPositions()
{
    const auto hexagonal = [](const std::string &a, const std::string &c, const std::string &group) {
        return "data_hexagonal\n_cell_length_a " + a + "\n_cell_length_b " + a + "\n_cell_length_c " + c
            + "\n_cell_angle_alpha 90\n_cell_angle_beta 90\n_cell_angle_gamma 120\n"
              "_space_group_name_H-M_alt '" + group + "'\n" + atoms;
    };
    // Published CIF files write 1/3 and 2/3 with four to six digits.
    for (const auto *xy : {"0.3333 0.6667", "0.33333 0.66667", "0.333333 0.666667", "0.3333333333 0.6666666667"}) {
        const auto zincite = importCif(hexagonal("3.2495", "5.2069", "P 63 m c")
            + "Zn1 Zn " + xy + " 0\nO1 O " + xy + " 0.3821\n");
        check(zincite.model.sites().size() == 4, "Rounded special position was split into several atoms");
        check(zincite.model.coordinationShells({0, {}}, 1)[0] == 4, "Expected tetrahedral Zn");
        check(zincite.model.freeCoordinates(0).size() == 1, "Expected only z to be free in wurtzite");
        check(checkSpaceGroup(zincite.model, zincite.inputOperations, zincite.declaredNumber).number == 186,
              "Wrong wurtzite space group");
        check(importCif(exportCif(zincite)).model.sites().size() == 4, "Wurtzite did not round-trip");
    }
    const auto quartz = importCif(hexagonal("4.9137", "5.4047", "P 32 2 1")
        + "Si1 Si 0.4697 0 0.6667\nO1 O 0.4135 0.2669 0.7858\n");
    check(quartz.model.reducedFormula() == "SiO2" && quartz.model.coordinationShells({0, {}}, 1)[0] == 4,
          "Rounded z coordinate changed the composition of quartz");

    // Only some of the images lie within the tolerance here. The atom must not stop halfway.
    const auto edge = importCif(hexagonal("8", "11", "P 6") + "C1 C 0.9984 0 0.1667\n");
    check(importCif(exportCif(edge)).model.sites().size() == edge.model.sites().size(),
          "Position close to the tolerance did not round-trip");
    const auto general = importCif(hexagonal("8", "11", "P 6") + "C1 C 0.99 0 0.1667\n");
    check(general.model.sites().size() == 6 && std::abs(general.model.sites()[0].fractional[0] - .99) < 1e-12,
          "A distinct position was moved onto the axis");
}

void checkSymmetryTags()
{
    const auto unknown = importCif(cubic + "_symmetry_equiv_pos_as_xyz ?\n_space_group_IT_number 225\n" + atoms
        + "Na1 Na 0 0 0\nCl1 Cl .5 .5 .5\n");
    check(unknown.operationCount == 192, "An unknown operation list should fall back to the number");
    const auto bismuth = importCif(R"(data_bismuth
_cell_length_a 4.746
_cell_length_b 4.746
_cell_length_c 4.746
_cell_angle_alpha 57.23
_cell_angle_beta 57.23
_cell_angle_gamma 57.23
_space_group_IT_number 166
)" + atoms + "Bi1 Bi .2339 .2339 .2339\n");
    check(bismuth.operationCount == 12 && bismuth.model.sites().size() == 2
          && bismuth.model.coordinationShells({0, {}}, 1)[0] == 3, "Rhombohedral cell was read with hexagonal axes");
}

void checkInvalidFiles()
{
    for (const auto &input : {std::string("data_bad"), cubic + atoms + "Si1 Si ? 0 0\n",
                            cubic + "_space_group_name_H-M_alt 'Not a space group'\n" + atoms + "C1 C 0 0 0\n",
                            cubic + "_space_group_symop_operation_xyz '-x,-y,-z'\n" + atoms + "C1 C 0 0 0\n"}) {
        bool rejected = false;
        try {
            importCif(input);
        } catch (const std::exception &) {
            rejected = true;
        }
        check(rejected, "An invalid CIF was accepted");
    }
}

void checkSymmetryRevision()
{
    const std::string base = R"(data_shifted
_cell_length_a 6.5
_cell_length_b 8.6
_cell_length_c 10.4
_cell_angle_alpha 93
_cell_angle_beta 95
_cell_angle_gamma 90.4
_space_group_IT_number 1
)" + atoms + "_atom_site_occupancy\nNa1 Na .09 .23 .01 1\nO1 O .34 .03 .77 .75\nO2 O .906 .404 .956 .75\n";
    const auto detect = [](const CifImport &c) {
        return checkSpaceGroup(c.model, c.inputOperations, c.declaredNumber);
    };
    const auto answer = detect(importCif(base + "Na2 Na .15601 .204 .716 1\n"));
    check(answer.number == 2 && answer.independentSites == 2 && !answer.revisedCif.empty(),
          "Missed off-origin inversion with coordinate rounding");
    const auto restored = importCif(answer.revisedCif);
    check(restored.blockName == "Crystalithm", "Incorrect revised CIF block name");
    check(restored.operationCount == 2 && restored.model.sites().size() == 4
          && restored.hasPartialOccupancy && detect(restored).revisedCif.empty(), "Invalid reduced P -1 CIF");
    check(detect(importCif(base + "Na2 Na .156 .204 .716 .5\n")).number == 1,
          "Merged sites with different occupancies");
    const auto distorted = detect(importCif(base + "Na2 Na .176 .204 .716 1\n"));
    check(distorted.number == 1 && distorted.revisedCif.empty(), "False inversion above tolerance");
    const auto salt = importCif(cubic + "_space_group_IT_number 225\n" + atoms
        + "Na1 Na 0 0 0\nCl1 Cl .5 .5 .5\n");
    check(detect(salt).number == 225 && detect(salt).revisedCif.empty(), "Spurious revision of F-centred cell");

    // A screw and glide with half-cell translations, in an arbitrary shifted origin.
    const auto monoclinic = importCif(R"(data_screw
_cell_length_a 6
_cell_length_b 7
_cell_length_c 8
_cell_angle_alpha 90
_cell_angle_beta 107
_cell_angle_gamma 90
_space_group_IT_number 14
)" + atoms + "C1 C .13 .21 .32\nO1 O .26 .17 .41\n");
    auto shiftedSites = monoclinic.model.sites();
    for (auto &s : shiftedSites) {
        const Coordinates shift{.137, .211, .039};
        for (int axis = 0; axis < 3; ++axis) {
            s.fractional[axis] += shift[axis];
            s.fractional[axis] -= std::floor(s.fractional[axis]);
        }
    }
    const CrystalModel shifted(monoclinic.model.cell(), std::move(shiftedSites));
    const auto screw = checkSpaceGroup(shifted, {"x,y,z"}, 1);
    check(screw.number == 14 && screw.independentSites == 2 && importCif(screw.revisedCif).operationCount == 4,
          "Incorrect shifted screw/glide symmetry or exported equivalent positions");
}

}

int main()
{
    try {
        checkExplicitSymmetry();
        checkOrbitEditing();
        checkEditedCif();
        checkSpaceGroupFallbacks();
        checkNonOrthogonalCells();
        checkTypeFiltering();
        checkBismuthCoordination();
        checkBondDefaults();
        checkRoundedSpecialPositions();
        checkSymmetryTags();
        checkInvalidFiles();
        checkSymmetryRevision();
    } catch (const std::exception &error) {
        std::cerr << error.what() << '\n';
        return 1;
    }
}
