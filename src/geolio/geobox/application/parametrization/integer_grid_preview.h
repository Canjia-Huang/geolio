#pragma once

#include <geolio/CubeCover/integer_grid.h>
#include <geolio/common/log.h>
#include <geolio/geobox/colormap.h>
#include <geolio/geobox/object/mesh_object.h>
#include <memory>
#include <stdexcept>

namespace geolio::geobox
{
    inline bool accepts_integer_grid_mesh(const GEO::Mesh& mesh) {
        return mesh.vertices.dimension() == 3 && mesh.vertices.nb() &&
               mesh.cells.nb() && mesh.cells.are_simplices();
    }

    /// Build a detached preview for either UVW layout. Return null for empty charts.
    [[nodiscard]] inline std::shared_ptr<MeshObject> make_integer_grid_preview(
        const GEO::Mesh& mesh,
        GEO::Attribute<GEO::vec3>& uvw,
        const std::string& title,
        const bool include_cut_faces
        ) {
        GEO::Mesh wireframe;
        extract_integer_grid(mesh, uvw, wireframe, include_cut_faces);
        if (wireframe.vertices.nb() == 0)
            return nullptr;

        const auto grid = std::make_shared<MeshObject>(title, "", wireframe);
        if (wireframe.facets.nb()) grid->set_surface_transparency(0.55f);
        // A chart touching an integer triple may contribute only a point.
        const auto* attribute = wireframe.edges.nb() ? "edges.grid_axis" : "vertices.is_grid_point";
        if (!grid->display_attribute(attribute))
            LOG::Fail(std::runtime_error("Cannot display the integer grid attribute."));
        // Match the second entry in the attribute palette (currently rainbow).
        if (const auto* second = ColormapLibrary::instance().colormap(1))
            grid->set_colormap(second->name);
        return grid;
    }
}
