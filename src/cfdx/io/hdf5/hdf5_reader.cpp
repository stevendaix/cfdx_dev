// M0.9-T02 — HDF5 reader

#include "hdf5_reader.h"
#include "schema.h"

#include <H5public.h>
#include <H5Dpublic.h>
#include <H5Fpublic.h>
#include <H5Gpublic.h>
#include <H5Tpublic.h>
#include <H5Spublic.h>
#include <H5Apublic.h>
#include <H5Ppublic.h>
#ifdef CFDX_ENABLE_PARALLEL_HDF5
#include <H5FDmpi.h>
#include <H5FDmpio.h>
#endif
#ifdef CFDX_ENABLE_PARALLEL_HDF5
#include <mpi.h>
#endif
#include <cstdio>
#include <cstring>
#include <iostream>
#include <sstream>
#include <stdexcept>
#include <vector>
#include <string>
#include <iomanip>

namespace cfdx {
namespace io {

// Strict unsigned parse for HDF5 metadata strings. std::stoull alone
// accepts a leading '-' (wrapping to a huge value), a numeric prefix
// with trailing garbage ("3abc" -> 3), and patch types above the
// PatchType range truncated through its uint8_t underlying type
// (256 -> WALL). Writers emit plain digits via std::to_string.
static bool reader_parse_u64_strict(const std::string& text,
                                      std::uint64_t& out) {
    if (text.empty()) return false;
    for (char c : text) {
        if (c < '0' || c > '9') return false;
    }
    try {
        out = std::stoull(text);
    } catch (...) {
        return false;
    }
    return true;
}

static hid_t reader_create_file_access_plist()
{
    hid_t plist = H5Pcreate(H5P_FILE_ACCESS);
    if (plist < 0) return -1;
#ifdef CFDX_ENABLE_PARALLEL_HDF5
    int mpi_initialized = 0;
    int mpi_finalized = 0;
    MPI_Initialized(&mpi_initialized);
    if (mpi_initialized) MPI_Finalized(&mpi_finalized);
    if (mpi_initialized && !mpi_finalized) {
        if (H5Pset_fapl_mpio(plist, MPI_COMM_WORLD, MPI_INFO_NULL) < 0) {
            H5Pclose(plist);
            return -1;
        }
    }
#endif
    return plist;
}

static bool reader_read_dataset_double(hid_t loc_id, const char* name,
                                std::vector<double>& out,
                                int expected_rank = -1) {
    hid_t ds = H5Dopen2(loc_id, name, H5P_DEFAULT);
    if (ds < 0) return false;
    hid_t space = H5Dget_space(ds);
    hid_t type = H5Dget_type(ds);
    if (space < 0 || type < 0) {
        if (type >= 0) H5Tclose(type);
        if (space >= 0) H5Sclose(space);
        H5Dclose(ds);
        return false;
    }
    const int rank = H5Sget_simple_extent_ndims(space);
    if (rank < 0 || (expected_rank >= 0 && rank != expected_rank) ||
        H5Tget_class(type) != H5T_FLOAT || H5Tget_size(type) != sizeof(double)) {
        H5Tclose(type); H5Sclose(space); H5Dclose(ds);
        return false;
    }
    std::vector<hsize_t> dims(static_cast<std::size_t>(rank));
    H5Sget_simple_extent_dims(space, dims.data(), nullptr);
    hsize_t total = 1;
    for (hsize_t d : dims) total *= d;
    out.resize(static_cast<std::size_t>(total));
    herr_t status = total == 0 ? 0 :
        H5Dread(ds, H5T_NATIVE_DOUBLE, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
    H5Tclose(type); H5Sclose(space); H5Dclose(ds);
    return status >= 0;
}

static bool reader_read_dataset_u64(hid_t loc_id, const char* name,
                             std::vector<std::uint64_t>& out) {
    hid_t ds = H5Dopen2(loc_id, name, H5P_DEFAULT);
    if (ds < 0) return false;
    hid_t space = H5Dget_space(ds);
    hid_t type = H5Dget_type(ds);
    if (space < 0 || type < 0) {
        if (type >= 0) H5Tclose(type);
        if (space >= 0) H5Sclose(space);
        H5Dclose(ds);
        return false;
    }
    const int rank = H5Sget_simple_extent_ndims(space);
    if (rank != 1 || H5Tget_class(type) != H5T_INTEGER ||
        H5Tget_size(type) != sizeof(std::uint64_t) ||
        H5Tget_sign(type) != H5T_SGN_NONE) {
        H5Tclose(type); H5Sclose(space); H5Dclose(ds);
        return false;
    }
    hsize_t dim = 0;
    H5Sget_simple_extent_dims(space, &dim, nullptr);
    out.resize(static_cast<std::size_t>(dim));
    herr_t status = dim == 0 ? 0 :
        H5Dread(ds, H5T_NATIVE_UINT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
    H5Tclose(type); H5Sclose(space); H5Dclose(ds);
    return status >= 0;
}

static bool reader_read_dataset_i64(hid_t loc_id, const char* name,
                             std::vector<std::int64_t>& out) {
    hid_t ds = H5Dopen2(loc_id, name, H5P_DEFAULT);
    if (ds < 0) return false;
    hid_t space = H5Dget_space(ds);
    hid_t type = H5Dget_type(ds);
    if (space < 0 || type < 0) {
        if (type >= 0) H5Tclose(type);
        if (space >= 0) H5Sclose(space);
        H5Dclose(ds);
        return false;
    }
    const int rank = H5Sget_simple_extent_ndims(space);
    if (rank != 1 || H5Tget_class(type) != H5T_INTEGER ||
        H5Tget_size(type) != sizeof(std::int64_t) ||
        H5Tget_sign(type) != H5T_SGN_2) {
        H5Tclose(type); H5Sclose(space); H5Dclose(ds);
        return false;
    }
    hsize_t dim = 0;
    H5Sget_simple_extent_dims(space, &dim, nullptr);
    out.resize(static_cast<std::size_t>(dim));
    herr_t status = dim == 0 ? 0 :
        H5Dread(ds, H5T_NATIVE_INT64, H5S_ALL, H5S_ALL, H5P_DEFAULT, out.data());
    H5Tclose(type); H5Sclose(space); H5Dclose(ds);
    return status >= 0;
}

static std::uint64_t reader_fnv1a_update(std::uint64_t hash, const void* data, std::size_t size)
{
    const auto* bytes = static_cast<const std::uint8_t*>(data);
    for (std::size_t i = 0; i < size; ++i) {
        hash ^= bytes[i];
        hash *= 1099511628211ULL;
    }
    return hash;
}

template<class T>
static std::uint64_t reader_fnv1a_update_vector(std::uint64_t hash, const std::vector<T>& values)
{
    if (values.empty()) return hash;
    return reader_fnv1a_update(hash, values.data(), values.size() * sizeof(T));
}

static std::string reader_hash_hex(std::uint64_t hash)
{
    std::ostringstream os;
    os << std::hex << std::setw(16) << std::setfill('0') << hash;
    return os.str();
}

static bool reader_read_attr_str(hid_t loc_id, const char* name, std::string& out) {
    // Optional metadata must not emit an HDF5 diagnostic when absent.
    // H5Aopen() reports an error through HDF5's automatic error stack even
    // though a missing optional attribute is a normal compatibility case.
    if (H5Aexists(loc_id, name) <= 0) return false;
    hid_t attr = H5Aopen(loc_id, name, H5P_DEFAULT);
    if (attr < 0) return false;

    hid_t atype = H5Aget_type(attr);
    if (atype < 0) {
        H5Aclose(attr);
        return false;
    }

    // h5py writes scalar string attributes as HDF5 variable-length strings.
    // H5Tget_size() is then the size of a char* rather than the string length,
    // so reading into a char buffer corrupts the value. Handle variable-length
    // and fixed-length attributes separately.
    herr_t status = -1;
    if(H5Tis_variable_str(atype) > 0) {
        char* value = nullptr;
        status = H5Aread(attr, atype, &value);
        if(status >= 0 && value != nullptr) out = value;
        if(value != nullptr) H5free_memory(value);
    } else {
        hsize_t type_size = H5Tget_size(atype);
        if(type_size == 0) {
            type_size = H5Aget_storage_size(attr);
            if(type_size == 0) type_size = 1;
        }
        std::size_t buf_size = static_cast<std::size_t>(type_size) + 1;
        std::vector<char> buf(buf_size, '\0');
        status = H5Aread(attr, atype, buf.data());
        if(status >= 0) {
            out = buf.data();
            const auto nul = out.find_last_not_of('\0');
            if(nul == std::string::npos) out.clear();
            else out.erase(nul + 1);
        }
    }

    H5Tclose(atype);
    H5Aclose(attr);

    return status >= 0;
}

static std::vector<std::string> reader_parse_patch_metadata(const std::string& patches_str) {
    std::vector<std::string> result;
    if (patches_str.empty()) return result;
    size_t start = 0;
    while (start < patches_str.size()) {
        size_t end = patches_str.find(';', start);
        if (end == std::string::npos) end = patches_str.size();
        result.emplace_back(patches_str.substr(start, end - start));
        start = end + 1;
    }
    return result;
}

bool read_mesh_hdf5(const std::string& filename, cfdx::core::Mesh& mesh) {
    hid_t fapl = reader_create_file_access_plist();
    if (fapl < 0) return false;
    hid_t file = H5Fopen(filename.c_str(), H5F_ACC_RDONLY, fapl);
    H5Pclose(fapl);
    if (file < 0) return false;

    auto fail = [&](const std::string& reason) {
        std::cerr << "HDF5 integrity error in '" << filename
                  << "': " << reason << '\n';
        H5Fclose(file);
        return false;
    };

    std::string format_version, schema_version, topology_hash, geometry_hash, mesh_hash;
    const bool has_format = reader_read_attr_str(file, "format_version", format_version);
    const bool has_schema = reader_read_attr_str(file, "schema_version", schema_version);
    const bool has_topology = reader_read_attr_str(file, "topology_hash", topology_hash);
    const bool has_geometry = reader_read_attr_str(file, "geometry_hash", geometry_hash);
    const bool has_mesh = reader_read_attr_str(file, "mesh_hash", mesh_hash);
    const bool has_integrity_metadata = has_format || has_schema || has_topology || has_geometry || has_mesh;
    // Schema-v1 files written before geometry_hash was introduced remain readable.
    // New files carry geometry_hash and are validated when present.
    if (has_integrity_metadata && !(has_format && has_schema && has_topology && has_mesh))
        return fail("incomplete schema/integrity metadata");
    if (has_integrity_metadata) {
        std::uint64_t format_v = 0, schema_v = 0;
        if (!reader_parse_u64_strict(format_version, format_v) ||
            !reader_parse_u64_strict(schema_version, schema_v))
            return fail("invalid HDF5 format/schema version");
        if (format_v != CFDX_HDF5_FORMAT_VERSION)
            return fail("unsupported HDF5 format version " + format_version);
        if (schema_v != CFDX_HDF5_SCHEMA_VERSION)
            return fail("unsupported HDF5 schema version " + schema_version);
    }

    std::vector<double> pts;
    std::vector<std::uint64_t> fv, fo, owner, cf, co;
    std::vector<std::int64_t> neighbour;

    // A CFDX mesh is valid only if all core topology datasets are present.
    if (!reader_read_dataset_double(file, "points", pts, 2) ||
        !reader_read_dataset_u64(file, "face_vertices", fv) ||
        !reader_read_dataset_u64(file, "face_offsets", fo) ||
        !reader_read_dataset_u64(file, "owner", owner) ||
        !reader_read_dataset_i64(file, "neighbour", neighbour) ||
        !reader_read_dataset_u64(file, "cell_faces", cf) ||
        !reader_read_dataset_u64(file, "cell_offsets", co)) {
        return fail("missing required topology dataset");
    }

    if (pts.size() % 3 != 0 || fo.empty() || co.empty() ||
        fo.front() != 0 || co.front() != 0 ||
        fo.back() != fv.size() || co.back() != cf.size() ||
        owner.size() != neighbour.size() ||
        fo.size() - 1 != owner.size()) {
        return fail("invalid topology dataset dimensions or CSR terminal offsets");
    }


    const std::size_t n_points = pts.size() / 3;
    const std::size_t n_faces = fo.size() - 1;
    const std::size_t n_cells = co.size() - 1;
    if (has_integrity_metadata) {
        std::uint64_t topology = 1469598103934665603ULL;
        topology = reader_fnv1a_update_vector(topology, fv);
        if (n_faces > 0) topology = reader_fnv1a_update_vector(topology, fo);
        topology = reader_fnv1a_update_vector(topology, owner);
        topology = reader_fnv1a_update_vector(topology, neighbour);
        topology = reader_fnv1a_update_vector(topology, cf);
        if (n_cells > 0) topology = reader_fnv1a_update_vector(topology, co);
        if (topology_hash != reader_hash_hex(topology))
            return fail("topology integrity hash mismatch");

        std::vector<double> xs, ys, zs;
        xs.reserve(n_points); ys.reserve(n_points); zs.reserve(n_points);
        for (std::size_t i = 0; i < n_points; ++i) {
            xs.push_back(pts[i * 3]);
            ys.push_back(pts[i * 3 + 1]);
            zs.push_back(pts[i * 3 + 2]);
        }
        std::uint64_t geometry = 1469598103934665603ULL;
        geometry = reader_fnv1a_update_vector(geometry, xs);
        geometry = reader_fnv1a_update_vector(geometry, ys);
        geometry = reader_fnv1a_update_vector(geometry, zs);
        if (has_geometry && geometry_hash != reader_hash_hex(geometry))
            return fail("geometry integrity hash mismatch");

        std::uint64_t mesh = topology;
        mesh = reader_fnv1a_update_vector(mesh, xs);
        mesh = reader_fnv1a_update_vector(mesh, ys);
        mesh = reader_fnv1a_update_vector(mesh, zs);
        if (mesh_hash != reader_hash_hex(mesh))
            return fail("mesh integrity hash mismatch");
    }
    // Validate CSR offsets before converting uint64_t to size_t.
    for (std::size_t i = 1; i < fo.size(); ++i) {
        if (fo[i] < fo[i - 1] || fo[i] > fv.size()) return fail("face CSR offsets are not monotonic or exceed face-vertex storage");
    }
    for (std::size_t i = 1; i < co.size(); ++i) {
        if (co[i] < co[i - 1] || co[i] > cf.size()) return fail("cell CSR offsets are not monotonic or exceed cell-face storage");
    }

    mesh.clear();
    mesh.points().resize(n_points);
    for (std::size_t i = 0; i < n_points; ++i) {
        mesh.points().set(i, pts[i * 3], pts[i * 3 + 1], pts[i * 3 + 2]);
    }

    for (std::size_t f = 0; f < n_faces; ++f) {
        const std::uint64_t begin = fo[f];
        const std::uint64_t end = fo[f + 1];
        std::vector<cfdx::core::FaceConnectivity::Index> vertices;
        vertices.reserve(static_cast<std::size_t>(end - begin));
        for (std::uint64_t j = begin; j < end; ++j) {
            if (fv[j] >= n_points) return fail("face vertex index is outside the point array");
            vertices.push_back(
                static_cast<cfdx::core::FaceConnectivity::Index>(fv[j]));
        }
        // 2-vertex faces (edges) are valid for 2D meshes.
        if (vertices.size() < 2) return fail("face contains fewer than two vertices");
        mesh.faces().push_face(std::move(vertices));
    }

    mesh.ownership().resize(n_faces);
    for (std::size_t i = 0; i < n_faces; ++i) {
        if (owner[i] >= n_cells) return fail("owner index is outside the cell range");
        if (neighbour[i] < -1 ||
            (neighbour[i] >= 0 &&
             static_cast<std::uint64_t>(neighbour[i]) >= n_cells)) {
            return fail("neighbour index is outside the cell range");
        }
        mesh.ownership().set_owner(i, owner[i]);
        mesh.ownership().set_neighbour(i, neighbour[i]);
    }

    for (std::size_t c = 0; c < n_cells; ++c) {
        const std::uint64_t begin = co[c];
        const std::uint64_t end = co[c + 1];
        std::vector<cfdx::core::CellConnectivity::FaceId> faces;
        faces.reserve(static_cast<std::size_t>(end - begin));
        for (std::uint64_t j = begin; j < end; ++j) {
            if (cf[j] >= n_faces) return fail("cell-face index is outside the face range");
            faces.push_back(
                static_cast<cfdx::core::CellConnectivity::FaceId>(cf[j]));
        }
        if (faces.empty()) return fail("cell contains no faces");
        mesh.cells().push_cell(std::move(faces));
    }

    // Boundary patches are optional for an otherwise valid topological mesh,
    // but when present their metadata and CSR representation must agree.
    std::string patches_str;
    if (reader_read_attr_str(file, "boundary_patches", patches_str)) {
        const auto patch_entries = reader_parse_patch_metadata(patches_str);
        std::vector<std::uint64_t> patch_face_ids, patch_face_offsets;
        if (!reader_read_dataset_u64(file, "patch_face_ids", patch_face_ids) ||
            !reader_read_dataset_u64(file, "patch_face_offsets", patch_face_offsets) ||
            patch_face_offsets.empty() ||
            patch_face_offsets.front() != 0 ||
            patch_face_offsets.back() != patch_face_ids.size() ||
            patch_face_offsets.size() != patch_entries.size() + 1) {
            return fail("boundary patch metadata datasets are missing or inconsistent");
        }

        for (std::size_t i = 1; i < patch_face_offsets.size(); ++i) {
            if (patch_face_offsets[i] < patch_face_offsets[i - 1] ||
                patch_face_offsets[i] > patch_face_ids.size()) {
                return fail("boundary patch CSR offsets are invalid");
            }
        }

        cfdx::core::BoundaryPatches bp;
        for (std::size_t i = 0; i < patch_entries.size(); ++i) {
            const std::string& entry = patch_entries[i];
            const size_t p1 = entry.find(':');
            const size_t p2 = entry.find(':', p1 == std::string::npos ? 0 : p1 + 1);
            const size_t p3 = entry.find(':', p2 == std::string::npos ? 0 : p2 + 1);
            if (p1 == std::string::npos || p2 == std::string::npos ||
                p3 == std::string::npos) {
                return fail("boundary patch metadata entry is malformed");
            }

            cfdx::core::Patch patch;
            patch.name = entry.substr(0, p1);
            std::uint64_t start = 0, count = 0, type_raw = 0;
            if (!reader_parse_u64_strict(entry.substr(p1 + 1, p2 - p1 - 1), start) ||
                !reader_parse_u64_strict(entry.substr(p2 + 1, p3 - p2 - 1), count) ||
                !reader_parse_u64_strict(entry.substr(p3 + 1), type_raw) ||
                type_raw > static_cast<std::uint64_t>(cfdx::core::PatchType::UNKNOWN)) {
                return fail("boundary patch metadata entry is malformed");
            }
            patch.type = static_cast<cfdx::core::PatchType>(type_raw);
            try {

                const std::uint64_t offset_begin = patch_face_offsets[i];
                const std::uint64_t offset_end = patch_face_offsets[i + 1];
                if (count != offset_end - offset_begin ||
                    start > n_faces ||
                    start + count > n_faces) {
                    return fail("boundary patch face count/range is inconsistent");
                }

                patch.face_ids.reserve(static_cast<std::size_t>(count));
                for (std::uint64_t j = 0; j < count; ++j) {
                    const std::uint64_t face_id = patch_face_ids[offset_begin + j];
                    if (face_id >= n_faces) return fail("boundary patch references a face outside the mesh");
                    patch.face_ids.push_back(
                        static_cast<cfdx::core::FaceIndex>(face_id));
                }
            } catch (...) {
                return fail("mesh topology validation failed");
            }
            bp.add_patch(std::move(patch));
        }
        mesh.set_boundary(bp);
    } else {
        // Legacy/third-party CFDX-HDF5 meshes may omit boundary metadata.
        // Reconstruct a conservative generic boundary patch from the face
        // ownership array so the imported topology remains valid and usable.
        cfdx::core::BoundaryPatches bp;
        cfdx::core::Patch patch;
        patch.name = "boundary";
        patch.type = cfdx::core::PatchType::WALL;
        for (std::size_t f = 0; f < neighbour.size(); ++f) {
            if (neighbour[f] < 0)
                patch.face_ids.push_back(static_cast<cfdx::core::FaceIndex>(f));
        }
        if (!patch.face_ids.empty())
            bp.add_patch(std::move(patch));
        mesh.set_boundary(bp);
    }

    const bool valid = mesh.topo_validate().ok;
    H5Fclose(file);
    return valid;
}

bool read_field_hdf5(const std::string& filename,
                      cfdx::core::Field<double, cfdx::core::Location::CELL>& field) {
    hid_t fapl = reader_create_file_access_plist();
    if (fapl < 0) return false;
    hid_t file = H5Fopen(filename.c_str(), H5F_ACC_RDONLY, fapl);
    H5Pclose(fapl);
    if (file < 0) return false;

    hid_t grp = H5Gopen2(file, "fields", H5P_DEFAULT);
    if (grp < 0) { H5Fclose(file); return false; }

    std::vector<double> flat_values;
    if (!reader_read_dataset_double(grp, "values", flat_values)) {
        H5Gclose(grp); H5Fclose(file); return false;
    }

    std::string name, unit, dim_str;
    reader_read_attr_str(grp, "name", name);
    reader_read_attr_str(grp, "unit", unit);
    reader_read_attr_str(grp, "dimension", dim_str);

    std::uint64_t dim_raw = 0;
    if (!reader_parse_u64_strict(dim_str, dim_raw)) {
        H5Gclose(grp); H5Fclose(file); return false;
    }
    const std::size_t dim = static_cast<std::size_t>(dim_raw);
    if (dim == 0 || flat_values.size() % dim != 0) {
        H5Gclose(grp); H5Fclose(file); return false;
    }

    const std::size_t n = flat_values.size() / dim;
    field.set_dimension(dim);
    field.resize(n);

    field.metadata().name = name;
    field.metadata().unit = unit;
    field.metadata().dimension = dim;

    // De-interleave flat array (SoA layout: [x0,y0,z0, x1,y1,z1, ...])
    for (std::size_t c = 0; c < dim; ++c) {
        double* comp_data = field.component_data(c);
        for (std::size_t i = 0; i < n; ++i) {
            comp_data[i] = flat_values[i * dim + c];
        }
    }

    H5Gclose(grp);
    H5Fclose(file);
    return true;
}

}  // namespace io
}  // namespace cfdx
