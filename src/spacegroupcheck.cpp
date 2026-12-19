#include "cifimport.h"

#include <gemmi/cifdoc.hpp>
#include <gemmi/symmetry.hpp>
#include <gemmi/unitcell.hpp>
#include <spglib.h>

#include <algorithm>
#include <cmath>
#include <iomanip>
#include <locale>
#include <map>
#include <memory>
#include <sstream>
#include <stdexcept>

namespace crystal {
namespace {

bool sameOperations(const CrystalModel &model, const std::vector<std::string> &input, const SpglibDataset &data)
{
    if (input.size() != static_cast<std::size_t>(data.n_operations)) {
        return false;
    }
    for (const auto &triplet : input) {
        const auto op = gemmi::parse_triplet(triplet, 'x');
        bool found = false;
        for (int i = 0; i < data.n_operations && !found; ++i) {
            Coordinates delta{};
            bool sameRotation = true;
            for (int j = 0; j < 3; ++j) {
                for (int k = 0; k < 3; ++k) {
                    sameRotation &= op.rot[j][k] == data.rotations[i][j][k] * gemmi::Op::DEN;
                }
                delta[j] = std::remainder(data.translations[i][j] - double(op.tran[j]) / gemmi::Op::DEN, 1.);
            }
            const auto d = model.cell().cartesian(delta);
            found = sameRotation && std::hypot(d[0], d[1], d[2]) <= symmetryTolerance;
        }
        if (!found) {
            return false;
        }
    }
    return true;
}

gemmi::UnitCell standardCell(const SpglibDataset &data)
{
    const auto axis = [&](int i) -> gemmi::Vec3 {
        return {data.std_lattice[0][i], data.std_lattice[1][i], data.std_lattice[2][i]};
    };
    gemmi::UnitCell cell;
    cell.set_from_vectors(axis(0), axis(1), axis(2));
    return cell;
}

// Match the actual re-import against every idealized site in the same Hall setting.
void verifyExport(const std::string &text, const SpglibDataset &data, const gemmi::UnitCell &cell,
                  const std::vector<AtomSite> &species, const std::vector<AtomSite> &inputSites)
{
    const auto checked = importCif(text);
    const auto &sites = checked.model.sites();
    if (sites.size() != static_cast<std::size_t>(data.n_std_atoms)) {
        throw std::runtime_error("Symmetry export changed the number of expanded sites");
    }
    std::vector<bool> used(sites.size());
    for (int i = 0; i < data.n_std_atoms; ++i) {
        const auto &type = species.at(data.std_types[i] - 1);
        const auto *p = data.std_positions[i];
        const gemmi::Fractional expected{p[0], p[1], p[2]};
        std::size_t j = 0;
        for (; j < sites.size(); ++j) {
            const auto &s = sites[j];
            const auto &f = s.fractional;
            if (!used[j] && s.symbol == type.symbol && std::abs(s.occupancy - type.occupancy) <= 1e-6
                && cell.distance_sq(expected, {f[0], f[1], f[2]}) <= symmetryTolerance * symmetryTolerance) {
                used[j] = true;
                break;
            }
        }
        if (j == sites.size()) {
            throw std::runtime_error("Symmetry export failed the coordinate or occupancy check");
        }
    }
    // In a different cell setting x_standard = P*x_input + origin_shift (mod 1).
    for (const auto &original : inputSites) {
        Coordinates mapped{};
        for (int i = 0; i < 3; ++i) {
            mapped[i] = data.origin_shift[i];
            for (int j = 0; j < 3; ++j) {
                mapped[i] += data.transformation_matrix[i][j] * original.fractional[j];
            }
        }
        const gemmi::Fractional expected{mapped[0], mapped[1], mapped[2]};
        const bool present = std::any_of(sites.begin(), sites.end(), [&](const AtomSite &s) {
            const auto &f = s.fractional;
            return s.symbol == original.symbol && std::abs(s.occupancy - original.occupancy) <= 1e-6
                && cell.distance_sq(expected, {f[0], f[1], f[2]}) <= symmetryTolerance * symmetryTolerance;
        });
        if (!present) {
            throw std::runtime_error("Standardized coordinates differ from the input beyond the position tolerance");
        }
    }
}

} // namespace

SpaceGroupCheck checkSpaceGroup(const CrystalModel &model, const std::vector<std::string> &inputOperations,
                               int declaredNumber)
{
    double lattice[3][3];
    for (int i = 0; i < 3; ++i) {
        Coordinates unit{};
        unit[i] = 1;
        const auto basis = model.cell().cartesian(unit);
        for (int j = 0; j < 3; ++j) {
            lattice[j][i] = basis[j]; // The spglib C API takes basis vectors as columns.
        }
    }
    const auto &sites = model.sites();
    auto positions = std::make_unique<double[][3]>(sites.size());
    std::vector<int> types;
    std::vector<AtomSite> species;
    for (std::size_t i = 0; i < sites.size(); ++i) {
        const auto &s = sites[i];
        std::copy(s.fractional.begin(), s.fractional.end(), positions[i]);
        const auto type = std::find_if(species.begin(), species.end(), [&](const AtomSite &other) {
            return s.symbol == other.symbol && std::abs(s.occupancy - other.occupancy) <= 1e-6;
        });
        types.push_back(1 + static_cast<int>(type - species.begin()));
        if (type == species.end()) {
            species.push_back(s);
        }
    }
    std::unique_ptr<SpglibDataset, decltype(&spg_free_dataset)> dataset(
        spg_get_dataset(lattice, positions.get(), types.data(), static_cast<int>(sites.size()), symmetryTolerance),
        spg_free_dataset);
    if (!dataset) {
        throw std::runtime_error(spg_get_error_message(spg_get_error_code()));
    }
    const auto &data = *dataset;
    // The input and standardized cells may differ in centering and number of sites.
    // The primitive indices relate both lists to the same crystallographic orbits.
    std::map<int, int> primitiveOrbit;
    for (int i = 0; i < data.n_atoms; ++i) {
        primitiveOrbit[data.mapping_to_primitive[i]] = data.crystallographic_orbits[i];
    }
    std::map<int, std::vector<int>> orbits;
    for (int i = 0; i < data.n_std_atoms; ++i) {
        orbits[primitiveOrbit.at(data.std_mapping_to_primitive[i])].push_back(i);
    }
    SpaceGroupCheck result{data.international_symbol, data.spacegroup_number, orbits.size(), {}};
    const auto standardOps = gemmi::symops_from_hall(data.hall_symbol);
    if (const auto *setting = gemmi::find_spacegroup_by_ops(standardOps)) {
        result.symbol = setting->hm;
    }
    if ((!declaredNumber || declaredNumber == result.number) && sameOperations(model, inputOperations, data)) {
        return result;
    }

    const auto cell = standardCell(data);
    std::ostringstream out;
    out.imbue(std::locale::classic());
    out << std::setprecision(16) << "data_Crystalithm\n"
        << "_cell_length_a " << cell.a << "\n_cell_length_b " << cell.b << "\n_cell_length_c " << cell.c
        << "\n_cell_angle_alpha " << cell.alpha << "\n_cell_angle_beta " << cell.beta << "\n_cell_angle_gamma " << cell.gamma
        << "\n_space_group_IT_number " << result.number << "\n_space_group_name_H-M_alt "
        << gemmi::cif::quote(result.symbol) << "\n_space_group_name_Hall " << gemmi::cif::quote(data.hall_symbol)
        << "\nloop_\n_space_group_symop_id\n_space_group_symop_operation_xyz\n";
    int operationId = 0;
    for (const auto &op : standardOps) {
        out << ++operationId << " '" << op.triplet() << "'\n";
    }
    out << "loop_\n_atom_site_label\n_atom_site_type_symbol\n_atom_site_symmetry_multiplicity\n"
           "_atom_site_fract_x\n_atom_site_fract_y\n_atom_site_fract_z\n_atom_site_occupancy\n";
    int serial = 0;
    for (const auto &orbit : orbits) {
        const int i = orbit.second.front();
        const auto &s = species.at(data.std_types[i] - 1);
        const auto *p = data.std_positions[i];
        out << s.symbol << ++serial << ' ' << s.symbol << ' ' << orbit.second.size() << ' '
            << p[0] << ' ' << p[1] << ' ' << p[2] << ' ' << s.occupancy << '\n';
    }
    result.revisedCif = out.str();
    verifyExport(result.revisedCif, data, cell, species, sites);
    return result;
}

} // namespace crystal
