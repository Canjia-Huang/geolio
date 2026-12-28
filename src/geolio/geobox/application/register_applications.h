//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/8/29.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#ifndef GEOLIO_APPLICATIONS_H
#define GEOLIO_APPLICATIONS_H
#include "application_registry.h"
#include "attributes/local_feature_size_application.h"
#include "mesh/local_operation_optimization_application.h"
#include "parametrization/cubecover_application.h"
#include "parametrization/extract_integer_grid_application.h"
#include "parametrization/algohex_cubecover_application.h"
#include "mesh/mesh_clean_application.h"
#include "mesh/mesh_compute_border_application.h"
#include "mesh/mesh_connect_application.h"
#include "mesh/mesh_random_sampling_application.h"
#include "mesh/mesh_repair_colocate_application.h"
#include "mesh/mesh_repair_triangulate_application.h"
#include "mesh/motorcycle_complex_application.h"
#include "points/centroidal_voronoi_tesselation_application.h"
#include "points/restricted_voronoi_diagram_application.h"
#ifdef GEOLIO_ENABLE_COMISO
#include "directional/nrosy_field_application.h"
#endif
#include "directional/geogram_frame_field_application.h"
#include "directional/curvature_frame_field_application.h"
#include "directional/sh_frame_field_application.h"
#include "directional/algohex_sh_frame_field_application.h"
#include "directional/field_singularities_application.h"
#include "directional/streamline_tracing_application.h"
#include "attributes/attribute_manager_application.h"
#ifdef GEOLIO_ENABLE_MIQ
#include "parametrization/mixed_integer_quadrangulation_application.h"
#endif

namespace geolio::geobox
{
    /**
     * @brief Registers every built-in sub-application (BaseApplication
     *        subclasses) into the application registry.
     * @details Mirrors register_additional_MeshIOHandlers() from
     *          geolio/io/io.h: each concrete application is declared here
     *          with its sub-menu path, and GeoBoxApplication instantiates all
     *          of them by iterating the registry. The display name and the
     *          instance id are decided by the application class itself (see
     *          BaseApplication), so they are not repeated here.
     *
     *          This file is the single place to edit when adding a
     *          sub-application or a sub-menu:
     *            - the trailing arguments of
     *              geolio_register_BaseApplication_creator() are the labels of
     *              the parent sub-menus, outermost first, so
     *              ("Mesh", "Optimization") means
     *              Applications > Mesh > Optimization > entry;
     *            - leaving them out puts the entry in the "ungrouped"
     *              sub-menu;
     *            - applications sharing a path automatically share the
     *              sub-menu (created once, in registration order), and a
     *              sub-menu with no application in it never appears.
     *          The top menu bar (GeoBoxApplication::draw_application_menus())
     *          only walks the resulting tree, so it never needs to change.
     */
    inline void register_additional_Applications() {
        geolio_register_BaseApplication_creator(LocalFeatureSizeApplication,             "attributes");
        geolio_register_BaseApplication_creator(AttributeManagerApplication,             "attributes");
#ifdef GEOLIO_ENABLE_COMISO
        geolio_register_BaseApplication_creator(NRosyFieldApplication,                   "directional");
#endif
        geolio_register_BaseApplication_creator(GeogramFrameFieldApplication,            "directional");
        geolio_register_BaseApplication_creator(CurvatureFrameFieldApplication,          "directional");
        geolio_register_BaseApplication_creator(SphericalHarmonicsFrameFieldApplication, "directional");
        geolio_register_BaseApplication_creator(AlgoHexSHFrameFieldApplication,          "directional");
        geolio_register_BaseApplication_creator(FieldSingularitiesApplication,          "directional");
        geolio_register_BaseApplication_creator(StreamlineTracingApplication,            "directional");
        geolio_register_BaseApplication_creator(CentroidalVoronoiTesselationApplication, "points");
        geolio_register_BaseApplication_creator(RestrictedVoronoiDiagramApplication,     "points");
        geolio_register_BaseApplication_creator(MeshCleanApplication,                    "mesh");
        geolio_register_BaseApplication_creator(MeshComputeBorderApplication,            "mesh");
        geolio_register_BaseApplication_creator(MeshConnectApplication,                  "mesh");
        geolio_register_BaseApplication_creator(LocalOperationOptimizationApplication,   "mesh", "optimization");
        geolio_register_BaseApplication_creator(MeshRepairColocateApplication,           "mesh", "repair");
        geolio_register_BaseApplication_creator(MeshRepairTriangulateApplication,        "mesh", "repair");
        geolio_register_BaseApplication_creator(MeshRandomSamplingApplication,           "mesh");
        geolio_register_BaseApplication_creator(MotorcycleComplexApplication,            "mesh");
#ifdef GEOLIO_ENABLE_MIQ
        geolio_register_BaseApplication_creator(MixedIntegerQuadratulationApplication,   "parametrization");
        geolio_register_BaseApplication_creator(OptimizedMIQApplication,                "parametrization");
#endif
        geolio_register_BaseApplication_creator(CubeCoverApplication,                   "parametrization");
        geolio_register_BaseApplication_creator(AlgoHexCubeCoverApplication,            "parametrization");
        geolio_register_BaseApplication_creator(ExtractIntegerGridApplication,          "parametrization");
    }
}

#endif //GEOLIO_APPLICATIONS_H
