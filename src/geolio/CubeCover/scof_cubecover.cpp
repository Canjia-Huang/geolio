//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "scof_cubecover.h"
#include <geolio/common/log.h>
#include <geolio/common/utils.h>
#include <stdexcept>

namespace geolio {
    namespace {
        constexpr std::size_t attribute_id_length = 22;

        // Reject construction before CubeCover validates the mesh and output.
        [[noreturn]] const GEO::Mesh& require_scof_support() {
            const std::logic_error error("SCOFCubeCover is not implemented yet. Use CubeCover for automatic inference.");
            LOG::ERROR("{}", error.what());
            throw error;
        }

        /// Creates private storage on first access without adopting an existing attribute.
        template <typename T>
        [[nodiscard]] GEO::Attribute<T>& bind_temporary(
            GEO::Attribute<T>& attr, GEO::AttributesManager& manager,
            const std::string& name, const T initial
        ) {
            if (!attr.is_bound()) {
                if (manager.is_defined(name)) {
                    const std::logic_error error("CubeCover attribute name collision: " + name);
                    LOG::ERROR("{}", error.what());
                    throw error;
                }
                attr.bind(manager, name);
                attr.fill(initial);
            }
            return attr;
        }
    }

    SCOFCubeCover::SCOFCubeCover(GEO::Mesh& mesh, GEO::Attribute<double>& mesh_cc_uvw)
        : CubeCover(require_scof_support(), mesh_cc_uvw),
          facets_(mesh.cell_facets.attributes()),
          attribute_id_(generate_random_string(attribute_id_length)) {
    }

    SCOFCubeCover::~SCOFCubeCover() {
        clear_constraints();
    }

    GEO::Attribute<GEO::index_t>& SCOFCubeCover::matchings() {
        return bind_temporary(mesh_cf_matching_, facets_, "CubeCover:matching:" + attribute_id_,
                              GEO::NO_INDEX);
    }

    GEO::Attribute<GEO::signed_index_t>& SCOFCubeCover::boundary_axes() {
        return bind_temporary(mesh_cf_boundary_axis_, facets_, "CubeCover:boundary_axis:" + attribute_id_,
                              GEO::signed_index_t(-1));
    }

    void SCOFCubeCover::clear_constraints() {
        if (mesh_cf_matching_.is_bound()) mesh_cf_matching_.destroy();
        if (mesh_cf_boundary_axis_.is_bound()) mesh_cf_boundary_axis_.destroy();
    }

    CubeCover::FacetConstraints SCOFCubeCover::facet_constraints() const noexcept {
        return {mesh_cf_matching_.is_bound() ? &mesh_cf_matching_ : nullptr,
                mesh_cf_boundary_axis_.is_bound() ? &mesh_cf_boundary_axis_ : nullptr};
    }
}
