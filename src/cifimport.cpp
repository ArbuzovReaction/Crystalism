#include "cifimport.h"

#include <gemmi/cif.hpp>
#include <gemmi/numb.hpp>
#include <gemmi/small.hpp>
#include <gemmi/to_cif.hpp>

#include <algorithm>
#include <charconv>
#include <cmath>
#include <initializer_list>
#include <sstream>
#include <set>
#include <stdexcept>
#include <utility>

namespace crystal {
namespace {

std::string value(gemmi::cif::Block &block, std::initializer_list<const char *> tags)
{
    for (const auto *tag : tags) {
        if (const auto *raw = block.find_value(tag); raw && !gemmi::cif::is_null(*raw)) {
            return gemmi::cif::as_string(*raw);
        }
    }
    return {};
}

double number(const std::string &raw, const std::string &field)
{
    const double parsed = raw.empty() ? NAN : gemmi::cif::as_number(raw);
    if (!std::isfinite(parsed)) {
        throw std::runtime_error("Missing or invalid number: " + field);
    }
    return parsed;
}

std::vector<gemmi::Op> symmetry(gemmi::cif::Block &block, const UnitCell &cell, std::string &source)
{
    for (const auto *tag : {"_space_group_symop_operation_xyz", "_symmetry_equiv_pos_as_xyz",
                           "_space_group_symop.operation_xyz"}) {
        if (const auto column = block.find_values(tag)) {
            // "?" or "." means that the operations are not given. Fall back to the symbol or number.
            if (std::all_of(column.begin(), column.end(), gemmi::cif::is_null)) {
                continue;
            }
            source = tag;
            std::vector<gemmi::Op> operations;
            for (const auto &raw : column) {
                if (operations.size() >= 192) {
                    throw std::runtime_error("Too many explicit symmetry operations");
                }
                auto operation = gemmi::parse_triplet(gemmi::cif::as_string(raw), 'x').wrap();
                for (const auto &row : operation.rot) {
                    for (int coefficient : row) {
                        if (coefficient % gemmi::Op::DEN != 0 || std::abs(coefficient / gemmi::Op::DEN) > 4) {
                            throw std::runtime_error("Invalid crystallographic rotation");
                        }
                    }
                }
                if (std::abs(operation.det_rot()) != gemmi::Op::DEN * gemmi::Op::DEN * gemmi::Op::DEN) {
                    throw std::runtime_error("Singular or invalid symmetry operation");
                }
                operations.push_back(operation);
            }
            std::sort(operations.begin(), operations.end());
            operations.erase(std::unique(operations.begin(), operations.end()), operations.end());
            if (!std::binary_search(operations.begin(), operations.end(), gemmi::Op::identity())) {
                throw std::runtime_error("Symmetry list does not contain the identity");
            }
            for (const auto &first : operations) {
                for (const auto &second : operations) {
                    if (!std::binary_search(operations.begin(), operations.end(), first * second)) {
                        throw std::runtime_error("Incomplete symmetry operation list");
                    }
                }
            }
            return operations;
        }
    }

    const auto hall = value(block, {"_space_group_name_Hall", "_symmetry_space_group_name_Hall",
                                    "_space_group.name_Hall"});
    if (!hall.empty()) {
        source = "Hall: " + hall;
        return gemmi::symops_from_hall(hall.c_str()).all_ops_sorted();
    }
    const auto name = value(block, {"_space_group_name_H-M_alt", "_symmetry_space_group_name_H-M",
                                    "_space_group_name_H-M_full", "_space_group.name_H-M_alt"});
    const auto setting = value(block, {"_space_group_IT_coordinate_system_code"});
    const bool simpleSetting = setting == "1" || setting == "2" || setting == "H" || setting == "R";
    if (!name.empty()) {
        const auto *group = gemmi::find_spacegroup_by_name(name, cell.angles()[0], cell.angles()[2],
                                                          simpleSetting ? setting.c_str() : nullptr);
        if (!group) {
            throw std::runtime_error("Unrecognized Hermann-Mauguin space group: " + name);
        }
        source = "H-M: " + group->xhm();
        return group->operations().all_ops_sorted();
    }
    const auto rawNumber = value(block, {"_space_group_IT_number", "_symmetry_Int_Tables_number",
                                         "_space_group.IT_number"});
    if (!rawNumber.empty()) {
        const double parsed = number(rawNumber, "space group number");
        if (parsed < 1 || parsed > 230 || std::floor(parsed) != parsed) {
            throw std::runtime_error("Invalid space group number");
        }
        const auto &group = gemmi::get_spacegroup_reference_setting(static_cast<int>(parsed));
        if (!setting.empty() && (!simpleSetting || group.ext != setting.front())) {
            throw std::runtime_error("Specify symmetry operations or a space group symbol for this setting");
        }
        if (setting.empty() && group.ext == 'H') {
            // The reference setting uses hexagonal axes. The cell angles tell whether the file does too.
            const auto *axes = gemmi::find_spacegroup_by_name(group.hm, cell.angles()[0], cell.angles()[2]);
            if (axes && axes->ext == 'R') {
                source = "IT #" + rawNumber + " (rhombohedral axes: " + axes->xhm() + ")";
                return axes->operations().all_ops_sorted();
            }
        }
        source = "IT #" + rawNumber + " (reference setting: " + group.xhm() + ")";
        return group.operations().all_ops_sorted();
    }
    source = "P 1 (assumed; no symmetry tags)";
    return {gemmi::Op::identity()};
}

bool samePosition(const Coordinates &first, const Coordinates &second)
{
    for (std::size_t axis = 0; axis < first.size(); ++axis) {
        if (std::abs(std::remainder(first[axis] - second[axis], 1.0)) > 1e-6) {
            return false;
        }
    }
    return true;
}

// CIF files round special positions such as (1/3, 2/3, z) to 0.3333 0.6667. Symmetry then maps the
// atom to several points a few thousandths of an angstrom apart instead of onto itself.
// Averaging these images puts the atom back on the symmetry element. Near the tolerance only some of
// the images may count, so repeat until every operation that counts leaves the atom in place.
// An export of the result then expands to the same sites when it is imported again.
Coordinates snapToSpecialPosition(const Coordinates &position, const std::vector<gemmi::Op> &operations,
                                  const UnitCell &cell)
{
    auto current = position;
    for (int pass = 0; pass < 16; ++pass) {
        Coordinates sum{};
        int count = 0;
        bool rounded = false;
        for (const auto &operation : operations) {
            const auto image = operation.apply_to_xyz(current);
            Coordinates delta{};
            for (std::size_t axis = 0; axis < delta.size(); ++axis) {
                delta[axis] = std::remainder(image[axis] - current[axis], 1.0);
            }
            const auto d = cell.cartesian(delta);
            if (std::hypot(d[0], d[1], d[2]) > specialPositionTolerance) {
                continue;
            }
            ++count;
            for (std::size_t axis = 0; axis < delta.size(); ++axis) {
                sum[axis] += delta[axis];
                rounded |= std::abs(delta[axis]) > 1e-10;
            }
        }
        if (!rounded) {
            return current; // Exact coordinates come back untouched, including their last digit.
        }
        for (std::size_t axis = 0; axis < current.size(); ++axis) {
            current[axis] += sum[axis] / count;
        }
    }
    return position;
}

CifImport importBlock(gemmi::cif::Block &block, gemmi::cif::Table &table, double bondRatio)
{
    const UnitCell cell(
        {number(value(block, {"_cell_length_a", "_cell.length_a"}), "cell length a"),
         number(value(block, {"_cell_length_b", "_cell.length_b"}), "cell length b"),
         number(value(block, {"_cell_length_c", "_cell.length_c"}), "cell length c")},
        {number(value(block, {"_cell_angle_alpha", "_cell.angle_alpha"}), "cell angle alpha"),
         number(value(block, {"_cell_angle_beta", "_cell.angle_beta"}), "cell angle beta"),
         number(value(block, {"_cell_angle_gamma", "_cell.angle_gamma"}), "cell angle gamma")});
    std::string source;
    auto operations = symmetry(block, cell, source);
    // Assign the input label to the supplied representative, including after a save/reload.
    const auto identity = std::find(operations.begin(), operations.end(), gemmi::Op::identity());
    std::rotate(operations.begin(), identity, identity + 1);
    if (table.length() > 10000 || table.length() * operations.size() > 100000) {
        throw std::runtime_error("Too many atom sites and symmetry operations");
    }

    std::vector<AtomSite> sites;
    bool partial = false;
    for (auto row : table) {
        const auto label = row.has2(4) ? row.str(4) : std::string{};
        const auto symbol = row.has2(3) ? row.str(3) : label;
        gemmi::SmallStructure::Site chemical;
        if (!symbol.empty()) {
            gemmi::split_element_and_charge(symbol, &chemical);
        }
        if (chemical.element.atomic_number() == 0) {
            throw std::runtime_error("Unrecognized element at site: " + symbol);
        }
        const auto position = snapToSpecialPosition({number(row[0], label + " fract_x"),
                                                     number(row[1], label + " fract_y"),
                                                     number(row[2], label + " fract_z")}, operations, cell);
        const auto occupancy = row.has2(5) ? number(row[5], label + " occupancy") : 1.0;
        if (occupancy < 0 || occupancy > 1.000001) {
            throw std::runtime_error("Invalid occupancy at site: " + label);
        }
        if (occupancy == 0) {
            continue;
        }
        partial |= occupancy < 0.999999;
        std::size_t imageNumber = 0;
        for (const auto &operation : operations) {
            auto image = operation.apply_to_xyz(position);
            for (double &coordinate : image) {
                if (!std::isfinite(coordinate)) {
                    throw std::runtime_error("Invalid expanded fractional coordinate");
                }
                coordinate -= std::floor(coordinate);
                if (coordinate >= 1.0 - 1e-8 || coordinate < 1e-8) {
                    coordinate = 0;
                }
            }
            const auto existing = std::find_if(sites.begin(), sites.end(), [&image](const AtomSite &site) {
                return samePosition(site.fractional, image);
            });
            if (existing != sites.end()) {
                if (existing->symbol != chemical.element.name()
                    || std::abs(existing->occupancy - occupancy) > 1e-6) {
                    throw std::runtime_error("Overlapping sites with different elements or occupancies");
                }
                continue;
            }
            if (sites.size() >= 2000) {
                throw std::runtime_error("Expanded cell exceeds 2000 sites");
            }
            ++imageNumber;
            std::string imageLabel = label;
            if (!imageLabel.empty() && imageNumber > 1) {
                imageLabel += "#" + std::to_string(imageNumber);
            }
            sites.push_back({chemical.element.atomic_number(), image, chemical.element.name(),
                             std::move(imageLabel), occupancy, row.has2(3) ? symbol : chemical.element.name()});
        }
    }
    if (sites.empty()) {
        throw std::runtime_error("No occupied atomic sites");
    }
    std::vector<SymmetryOperation> transformations;
    for (const auto &operation : operations) {
        SymmetryOperation transformation{};
        for (std::size_t axis = 0; axis < 3; ++axis) {
            transformation.translation[axis] = static_cast<double>(operation.tran[axis]) / gemmi::Op::DEN;
            for (std::size_t component = 0; component < 3; ++component) {
                transformation.rotation[axis][component] = operation.rot[axis][component] / gemmi::Op::DEN;
            }
        }
        transformations.push_back(transformation);
    }
    std::vector<std::string> triplets;
    for (const auto &op : operations) {
        triplets.push_back(op.triplet());
    }
    int declaredNumber = 0;
    const auto rawNumber = value(block, {"_space_group_IT_number", "_symmetry_Int_Tables_number",
                                          "_space_group.IT_number"});
    auto name = value(block, {"_space_group_name_H-M_alt", "_symmetry_space_group_name_H-M",
                                    "_space_group_name_H-M_full", "_space_group.name_H-M_alt"});
    const auto hall = value(block, {"_space_group_name_Hall", "_symmetry_space_group_name_Hall", "_space_group.name_Hall"});
    const auto setting = value(block, {"_space_group_IT_coordinate_system_code", "_space_group.IT_coordinate_system_code"});
    if (!rawNumber.empty()) {
        const double parsed = gemmi::cif::as_number(rawNumber);
        if (parsed >= 1 && parsed <= 230 && parsed == std::floor(parsed)) {
            declaredNumber = static_cast<int>(parsed);
        }
    } else if (const auto *sg = gemmi::find_spacegroup_by_name(name, cell.angles()[0], cell.angles()[2])) {
        declaredNumber = sg->number;
    }
    if (name.empty()) {
        if (const auto *sg = gemmi::find_spacegroup_by_ops(gemmi::split_centering_vectors(operations))) {
            if (!declaredNumber || declaredNumber == sg->number) {
                name = sg->hm;
                declaredNumber = sg->number;
            }
        }
    }
    return {CrystalModel(cell, std::move(sites), transformations, bondRatio), block.name, source, operations.size(),
            partial, std::move(triplets), declaredNumber, name, hall, setting};
}

}

CifImport importCif(std::string_view contents, double bondRatio)
{
    if (contents.substr(0, 3) == "\xef\xbb\xbf") {
        contents.remove_prefix(3);
    }
    if (contents.empty()) {
        throw std::runtime_error("Empty CIF");
    }
    auto document = gemmi::cif::read_memory(contents.data(), contents.size(), "CIF");
    for (auto &block : document.blocks) {
        for (const auto *prefix : {"_atom_site_", "_atom_site."}) {
            auto table = block.find(prefix, {"fract_x", "fract_y", "fract_z", "?type_symbol",
                                             "?label", "?occupancy"});
            if (table.ok() && table.length() != 0) {
                return importBlock(block, table, bondRatio);
            }
        }
    }
    throw std::runtime_error("No data block with atomic fractional coordinates");
}

std::string exportCif(const CifImport &structure)
{
    const auto &model = structure.model;
    gemmi::cif::Block block(structure.blockName);
    const auto decimal = [](double value) {
        char buffer[64];
        const auto result = std::to_chars(buffer, buffer + sizeof(buffer), value);
        return std::string(buffer, result.ptr);
    };
    const char *lengthTags[] = {"_cell_length_a", "_cell_length_b", "_cell_length_c"};
    const char *angleTags[] = {"_cell_angle_alpha", "_cell_angle_beta", "_cell_angle_gamma"};
    for (int i = 0; i < 3; ++i) {
        block.set_pair(lengthTags[i], decimal(model.cell().lengths()[i]));
        block.set_pair(angleTags[i], decimal(model.cell().angles()[i]));
    }
    if (structure.declaredNumber)
        block.set_pair("_space_group_IT_number", std::to_string(structure.declaredNumber));
    if (!structure.hermannMauguin.empty())
        block.set_pair("_space_group_name_H-M_alt", gemmi::cif::quote(structure.hermannMauguin));
    if (!structure.hall.empty())
        block.set_pair("_space_group_name_Hall", gemmi::cif::quote(structure.hall));
    if (!structure.coordinateSystem.empty())
        block.set_pair("_space_group_IT_coordinate_system_code", gemmi::cif::quote(structure.coordinateSystem));
    auto &operations = block.init_loop("_space_group_symop_", {"id", "operation_xyz"});
    for (const auto &op : structure.inputOperations)
        operations.add_row({std::to_string(operations.length() + 1), gemmi::cif::quote(op)});

    auto &atoms = block.init_loop("_atom_site_", {"label", "type_symbol", "symmetry_multiplicity",
                                                 "fract_x", "fract_y", "fract_z", "occupancy"});
    const auto &representatives = model.atomTypeRepresentatives();
    std::vector<int> counts(representatives.size());
    for (std::size_t i = 0; i < model.sites().size(); ++i) ++counts[model.atomType(i)];
    std::set<std::string> labels;
    for (const auto site : representatives) {
        const auto &s = model.sites()[site];
        auto label = s.label;
        for (std::size_t serial = site + 1; label.empty() || !labels.insert(label).second; ++serial)
            label = s.symbol + std::to_string(serial);
        // A quoted label can also be a CIF keyword (for example 'loop_').
        auto quoted = gemmi::cif::quote(label);
        if (quoted == label) quoted = "'" + label + "'";
        atoms.add_row({quoted, gemmi::cif::quote(s.typeSymbol.empty() ? s.symbol : s.typeSymbol),
                       std::to_string(counts[model.atomType(site)]), decimal(s.fractional[0]),
                       decimal(s.fractional[1]), decimal(s.fractional[2]), decimal(s.occupancy)});
    }
    std::ostringstream out;
    gemmi::cif::write_cif_block_to_stream(out, block);
    auto text = out.str();
    // An edit can place two independent groups on top of each other. The importer would
    // merge or reject them. Check the serialized cell before replacing a destination file.
    const auto restored = importCif(text);
    const auto &sites = model.sites();
    const auto &expanded = restored.model.sites();
    if (expanded.size() != sites.size())
        throw std::runtime_error("Coincident sites: re-import would change the expanded site count");
    for (std::size_t i = 0; i < sites.size(); ++i) {
        if (expanded[i].symbol != sites[i].symbol || expanded[i].occupancy != sites[i].occupancy
            || !samePosition(expanded[i].fractional, sites[i].fractional)) {
            throw std::runtime_error("Re-import would change the edited sites");
        }
    }
    return text;
}

}
