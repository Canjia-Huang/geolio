//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/12/24.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_SCOF_CUBECOVER_H
#define GEOLIO_SCOF_CUBECOVER_H

#include "cubecover.h"
#include <string>

namespace geolio {
    /**
     * @brief Integrates an existing singularity-constrained octahedral field.
     *
     * Supply frame gradients through CubeCover::solve() and the prescribed
     * topology through matchings() and boundary_axes(). This adapter does
     * not generate the field or search for a compatible singularity graph.
     * The two inputs are independent. Until requested, each is inferred by
     * CubeCover. Explicit inputs persist across solves, including meta-mesh solves.
     *
     * @pre Keep the mesh topology fixed while using prescribed facet data.
     *      The solver owns the returned attributes. Only edit their values,
     *      never unbind, resize, destroy or rebind them.
     */
    class SCOFCubeCover : public CubeCover {
    public:
        /**
         * @brief Binds a tetrahedral domain and a caller-owned UVW output.
         * @param[in,out] mesh Domain whose cell facets host temporary constraints.
         * @param[out] mesh_cc_uvw Three-component cell-corner attribute.
         * @pre Both arguments must outlive this instance.
         */
        SCOFCubeCover(GEO::Mesh& mesh, GEO::Attribute<double>& mesh_cc_uvw);

        /// Releases only this instance's temporary cell-facet attributes.
        ~SCOFCubeCover() override;

        /**
         * @brief Enables prescribed rotations on first access.
         * @return Cell-facet attribute initialized to GEO::NO_INDEX. Set both
         *         sides of every interior face to mutually inverse indices in
         *         OCTAHEDRAL_ROTATIONS_3D. Each rotation maps from the cell
         *         owning mesh.cells.facet(c,lf) to its neighbor.
         */
        [[nodiscard]] GEO::Attribute<GEO::index_t>& matchings();

        /**
         * @brief Enables prescribed boundary alignment on first access.
         * @return Cell-facet attribute initialized to -1 (free). Use 0, 1 or 2
         *         for constant U, V or W. IntegerGridMap requires an axis on
         *         every boundary face. Interior entries are ignored.
         */
        [[nodiscard]] GEO::Attribute<GEO::signed_index_t>& boundary_axes();

        /// Discards both prescribed inputs and restores automatic inference.
        void clear_constraints();

    protected:
        /// Supplies only those constraints explicitly requested by the caller.
        [[nodiscard]] FacetConstraints facet_constraints() const noexcept override;

    private:
        GEO::AttributesManager& facets_;
        const std::string attribute_id_;
        GEO::Attribute<GEO::index_t> mesh_cf_matching_;
        GEO::Attribute<GEO::signed_index_t> mesh_cf_boundary_axis_;
    };
}

#endif // GEOLIO_SCOF_CUBECOVER_H
