#include <geolio/geobox/application/register_applications.h>
#include <gtest/gtest.h>
#include <set>
#include <numbers>
#include <cmath>

namespace geolio::test
{
    namespace
    {
        /// Expose the same actions used by the ImGui controls without a renderer.
        template <class Application>
        class FramePanel : public Application {
        public:
            using Application::Application;
            using Application::accepts;
            using Application::perform;
            using Application::draw_window_contents;
            using Application::slider_width_;
            using Application::vertices_;
        };

        class SmoothPanel : public FramePanel<geobox::SphericalHarmonicsFrameFieldApplication> {
        public:
            using FramePanel::FramePanel;
            using SphericalHarmonicsFrameFieldApplication::mode_;
            using SphericalHarmonicsFrameFieldApplication::initial_weight_;
        };

        /// Two tetrahedra sharing a face. Leave connectivity and borders to the application.
        std::shared_ptr<geobox::MeshObject> make_frame_source(bool surface = false) {
            GEO::Mesh mesh;
            mesh.vertices.create_vertices(5);
            mesh.vertices.point(0) = GEO::vec3(0, 0, 0);
            mesh.vertices.point(1) = GEO::vec3(1, 0, 0);
            mesh.vertices.point(2) = GEO::vec3(0, 1, 0);
            mesh.vertices.point(3) = GEO::vec3(0, 0, 1);
            mesh.vertices.point(4) = GEO::vec3(0, 0, -1);
            mesh.cells.create_tet(0, 1, 2, 3);
            mesh.cells.create_tet(0, 2, 1, 4);
            if (surface) {
                mesh.cells.connect();
                mesh.cells.compute_borders();
                mesh.cells.clear();
                mesh.facets.connect();
            }
            return std::make_shared<geobox::MeshObject>("sample", "", mesh);
        }

        void check_result(const geobox::ApplicationObjects& scene,
                          const std::shared_ptr<geobox::MeshObject>& source,
                          GEO::MeshElementsFlags elements, bool orthonormal) {
            const auto result = std::dynamic_pointer_cast<geobox::DirectionalObject>(scene.back());
            ASSERT_NE(result, nullptr);
            EXPECT_EQ(result->mesh_object().lock(), source);
            EXPECT_EQ(result->subelements(), elements);
            EXPECT_EQ(result->vectors_nb_per_element(), 3);
            ASSERT_EQ(result->nb_frames(), source->mesh().get_subelements_by_type(elements).nb());
            for (GEO::index_t i = 0; i < result->nb_frames(); ++i) {
                const Eigen::Map<const Eigen::Matrix3d> axes(result->frames() + 9 * i);
                EXPECT_TRUE(axes.allFinite());
                if (orthonormal) {
                    EXPECT_NEAR(axes.determinant(), 1., 1e-10);
                    EXPECT_LT((axes.transpose() * axes - Eigen::Matrix3d::Identity()).norm(), 1e-10);
                }
            }
        }
    }

    template <class Application>
    struct CoverPanel : Application {
        using Application::Application;
        using Application::accepts;
        using Application::draw_window_contents;
        using Application::message_;
        using Application::make_grid;
        using Application::include_cut_faces_;
        using Application::mode_;
        using Application::perform;
        using Application::scale_;
        using Application::selected_field_;
        using Application::slider_width_;
    };

    using CubeCoverPanel = CoverPanel<geobox::CubeCoverApplication>;
    using AlgoHexCoverPanel = CoverPanel<geobox::AlgoHexCubeCoverApplication>;

    TEST(FrameFieldApplications, CubeCoverPreviewWithoutEdges) {
        geobox::ApplicationObjects scene;
        CubeCoverPanel panel(scene);
        const auto source = make_frame_source();
        const auto& mesh = source->mesh();
        GEO::Attribute<GEO::vec3> uvw;
        uvw.bind(mesh.cell_corners.attributes(), "test_uvw");
        // A translated chart contained strictly within one lattice cell is empty.
        for (const auto t : mesh.cells) {
            for (GEO::index_t i = 0; i < 4; ++i) {
                const auto& p = mesh.vertices.point(mesh.cells.vertex(t, i));
                for (GEO::index_t k = 0; k < 3; ++k)
                    uvw[mesh.cells.corner(t, i)][k] = 0.5 + 0.1 * p[k];
            }
        }
        EXPECT_FALSE(panel.make_grid(mesh, uvw, "empty"));
        // Only the origin is integral. Every outgoing edge has three positive components.
        for (const auto t : mesh.cells)
            for (GEO::index_t k = 0; k < 3; ++k)
                uvw[mesh.cells.corner(t, 0)][k] = 0.;
        const auto points = panel.make_grid(mesh, uvw, "points");
        ASSERT_TRUE(points);
        EXPECT_EQ(points->mesh().vertices.nb(), 2u);
        EXPECT_EQ(points->mesh().edges.nb(), 0u);
        EXPECT_EQ(points->displayed_attribute(), "vertices.is_grid_point");
    }

    TEST(FrameFieldApplications, BothCubeCoverPreviewsIncludeCutsByDefault) {
        geobox::ApplicationObjects scene;
        const auto source = make_frame_source();
        const auto& mesh = source->mesh();
        GEO::Attribute<GEO::vec3> uvw(mesh.cell_corners.attributes(), "test_uvw");
        for (const auto t : mesh.cells)
            for (GEO::index_t i = 0; i < 4; ++i)
                uvw[mesh.cells.corner(t, i)] = mesh.vertices.point(mesh.cells.vertex(t, i)) + GEO::vec3(t, 0, 0);

        const auto check = [&](auto& panel) {
            const auto grid = panel.make_grid(mesh, uvw, "sample");
            ASSERT_TRUE(grid);
            EXPECT_EQ(grid->mesh().facets.nb(), 1u);
            EXPECT_EQ(grid->displayed_attribute(), "edges.grid_axis");
            EXPECT_FLOAT_EQ(grid->surface_alpha(), 1.f);
            panel.include_cut_faces_ = false;
            const auto lines = panel.make_grid(mesh, uvw, "sample");
            ASSERT_TRUE(lines);
            EXPECT_EQ(lines->mesh().facets.nb(), 0u);
            EXPECT_EQ(lines->mesh().edges.nb(), grid->mesh().edges.nb());
        };
        CubeCoverPanel cover(scene);
        AlgoHexCoverPanel algohex(scene);
        check(cover);
        check(algohex);
    }

    struct GridPanel : geobox::ExtractIntegerGridApplication {
        using ExtractIntegerGridApplication::ExtractIntegerGridApplication;
        using ExtractIntegerGridApplication::compatible;
        using ExtractIntegerGridApplication::include_cut_faces_;
        using ExtractIntegerGridApplication::draw_window_contents;
        using ExtractIntegerGridApplication::message_;
        using ExtractIntegerGridApplication::perform;
        using ExtractIntegerGridApplication::selected_uvw_;
        using ExtractIntegerGridApplication::slider_width_;
    };

    TEST(FrameFieldApplications, ExtractGridFromStoredChartsWithoutField) {
        const auto source = make_frame_source();
        geobox::ApplicationObjects scene{source};
        GridPanel panel(scene);
        auto& mesh = source->mesh();
        auto& attributes = mesh.cell_corners.attributes();
        GEO::Attribute<double> scalar(attributes, "scalar");
        GEO::Attribute<double> wrong_domain;
        wrong_domain.create_vector_attribute(mesh.vertices.attributes(), "uvw", 3);
        for (const auto& info : source->attribute_infos())
            EXPECT_FALSE(panel.compatible(info));
        panel.perform(source);
        EXPECT_EQ(scene.size(), 1u);
        EXPECT_TRUE(source->visible());

        GEO::Attribute<GEO::vec3> uvw(attributes, "uvw");
        for (const auto t : mesh.cells) {
            for (GEO::index_t j = 0; j < 4; ++j) {
                const auto& p = mesh.vertices.point(mesh.cells.vertex(t, j));
                uvw[mesh.cells.corner(t, j)] = GEO::vec3(0.5, 0.5, 0.5) + 0.1 * p;
            }
        }
        for (const auto& info : source->attribute_infos())
            if (panel.compatible(info)) panel.selected_uvw_ = info;
        ASSERT_EQ(panel.selected_uvw_.full_name(), "cell_corners.uvw");
        panel.perform(source);
        EXPECT_EQ(scene.size(), 1u);
        EXPECT_TRUE(source->visible());
        for (const auto t : mesh.cells)
            for (GEO::index_t j = 0; j < 4; ++j)
                uvw[mesh.cells.corner(t, j)] = 2.0 * mesh.vertices.point(mesh.cells.vertex(t, j));
        panel.perform(source);
        ASSERT_EQ(scene.size(), 2u) << panel.message_;
        const auto grid = std::dynamic_pointer_cast<geobox::MeshObject>(scene.back());
        ASSERT_TRUE(grid);
        EXPECT_EQ(grid->name(), "Integer Grid (sample)");
        EXPECT_EQ(grid->displayed_attribute(), "edges.grid_axis");
        EXPECT_EQ(grid->mesh().edges.nb(), 24u);
        EXPECT_EQ(grid->mesh().vertices.nb(), 20u);
        EXPECT_FALSE(source->visible());
        EXPECT_EQ(uvw[1].x, 2.0);
        source->set_visible(true);
        // Both charts miss the lattice. A fractional translation still gives a visible cut.
        EXPECT_FALSE(panel.include_cut_faces_);
        panel.include_cut_faces_ = true;
        for (const auto t : mesh.cells) {
            for (GEO::index_t j = 0; j < 4; ++j) {
                const auto& p = mesh.vertices.point(mesh.cells.vertex(t, j));
                uvw[mesh.cells.corner(t, j)] = GEO::vec3(0.5 + 0.1 * t, 0.5, 0.5) + 0.1 * p;
            }
        }
        panel.perform(source);
        ASSERT_EQ(scene.size(), 3u) << panel.message_;
        const auto cuts = std::dynamic_pointer_cast<geobox::MeshObject>(scene.back());
        ASSERT_TRUE(cuts);
        EXPECT_EQ(cuts->mesh().facets.nb(), 1u);
        EXPECT_EQ(cuts->mesh().edges.nb(), 0u);
        EXPECT_FLOAT_EQ(cuts->surface_alpha(), 1.f);
        source->set_visible(true);
        uvw.destroy();
        panel.perform(source);
        EXPECT_FALSE(attributes.is_defined("uvw"));
        EXPECT_TRUE(source->visible());
        EXPECT_EQ(scene.size(), 3u);
    }

    TEST(FrameFieldApplications, ParametrizationMenu) {
        geobox::register_additional_Applications();
        geobox::ApplicationObjects scene;
        std::set<std::string> expected{"CubeCover", "CubeCover (AlgoHex)", "Extract Integer Grid"};
#ifdef GEOLIO_ENABLE_MIQ
        expected.insert("Mixed integer quadrangulation");
        expected.insert("Mixed integer quadrangulation (optimized)");
#endif
        for (const auto& entry : geobox::BaseApplicationRegistry::instance().entries()) {
            const auto name = entry.creator(entry.menu_path, scene)->application_name();
            if (name == "CubeCover" || name == "CubeCover (AlgoHex)" ||
                name == "Extract Integer Grid" || name == "Mixed integer quadrangulation" ||
                name == "Mixed integer quadrangulation (optimized)") {
                EXPECT_EQ(entry.menu_path, std::vector<std::string>{"parametrization"}) << name;
                EXPECT_EQ(expected.erase(name), 1u) << name;
            }
        }
        EXPECT_TRUE(expected.empty());
    }

    template <class Panel>
    void check_cover(
        const char* attribute,
        const char* expected_grid_name,
        CubeCover::Mode default_mode
        ) {
        geobox::ApplicationObjects scene;
        const auto source = make_frame_source();
        const auto other = make_frame_source();
        auto& attributes = source->mesh().cell_corners.attributes();
        const auto field = std::make_shared<geobox::DirectionalObject>("unit","",3,
            std::vector<double>{1,0,0,0,1,0,0,0,1,1,0,0,0,1,0,0,0,1});
        scene = {source,other,field};
        Panel panel(scene);
        EXPECT_FALSE(panel.accepts(make_frame_source(true)->mesh()));
        EXPECT_EQ(panel.mode_,static_cast<int>(default_mode));
        panel.perform(source);
        EXPECT_FALSE(attributes.is_defined(attribute));
        EXPECT_FALSE(panel.message_.empty());
        panel.selected_field_ = field;
        ASSERT_TRUE(field->attach_to(other,GEO::MESH_CELLS));
        panel.perform(source);
        EXPECT_FALSE(attributes.is_defined(attribute));
        ASSERT_TRUE(field->attach_to(source,GEO::MESH_CELLS));
        panel.mode_ = static_cast<int>(CubeCover::Mode::Seamless);
        panel.scale_ = 2;
        auto& library = geobox::ColormapLibrary::instance();
        std::vector<geobox::ColormapInfo> palettes(3);
        palettes[0].name = "french";
        palettes[1].name = "rainbow";
        palettes[2].name = geobox::RANDOM_COLORMAP_NAME;
        library.set_colormaps(std::move(palettes));
        panel.perform(source);
        const auto preview = std::dynamic_pointer_cast<geobox::MeshObject>(scene.back());
        EXPECT_TRUE(preview && preview->colormap_name() == "rainbow");
        library.set_colormaps({});
        ASSERT_TRUE(GEO::Attribute<GEO::vec3>::is_defined(attributes, attribute)) << panel.message_;
        GEO::Attribute<GEO::vec3> output(attributes, attribute);
        EXPECT_NEAR(output[1][0] - output[0][0],2.,1e-12);
        EXPECT_NEAR(output[2][1] - output[0][1],2.,1e-12);
        EXPECT_NEAR(output[3][2] - output[0][2],2.,1e-12);
        ASSERT_EQ(scene.size(), 4u);
        const auto grid = std::dynamic_pointer_cast<geobox::MeshObject>(scene.back());
        ASSERT_TRUE(grid);
        EXPECT_EQ(grid->name(), expected_grid_name);
        EXPECT_TRUE(grid->visible());
        EXPECT_FALSE(source->visible());
        EXPECT_FALSE(field->visible());
        EXPECT_TRUE(other->visible());
        EXPECT_EQ(grid->painting_mode(), geobox::PaintingMode::ATTRIBUTE);
        EXPECT_EQ(grid->displayed_attribute(), "edges.grid_axis");
        // Each scale-two simplex contributes 10 points and 12 segments independently.
        EXPECT_EQ(grid->mesh().vertices.nb(), 20u);
        EXPECT_EQ(grid->mesh().edges.nb(), 24u);
        EXPECT_EQ(grid->mesh().cells.nb(), 0u);
        EXPECT_TRUE(grid->mesh().vertices.attributes().is_defined("is_grid_point"));
        EXPECT_TRUE(GEO::Attribute<GEO::index_t>::is_defined(grid->mesh().vertices.attributes(), "cell_index", 1));
        EXPECT_TRUE(GEO::Attribute<GEO::index_t>::is_defined(grid->mesh().edges.attributes(), "cell_index", 1));
        EXPECT_EQ(source->mesh().edges.nb(), 0u);
        output.fill(GEO::vec3(42, 42, 42));
        panel.selected_field_.reset();
        panel.perform(source);
        for (GEO::index_t i = 0; i < output.size(); ++i)
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_EQ(output[i][k], 42);
        const auto bad = std::make_shared<geobox::DirectionalObject>("bad","",3,std::vector<double>(18));
        ASSERT_TRUE(bad->attach_to(source,GEO::MESH_CELLS));
        panel.selected_field_ = bad;
        panel.perform(source);
        EXPECT_FALSE(panel.message_.empty());
        for (GEO::index_t i = 0; i < output.size(); ++i)
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_EQ(output[i][k], 42);
        EXPECT_EQ(scene.size(), 4u);
        EXPECT_EQ(scene.back(), grid);
    }

    TEST(FrameFieldApplications, CubeCoverSuppliedFrames) {
        check_cover<CubeCoverPanel>("cubecover_uvw", "CubeCover Grid (sample)", CubeCover::Mode::IntegerGridMap);
    }

    TEST(FrameFieldApplications, AlgoHexDefaultsToIntegerGridOnUnitCube) {
        GEO::Mesh mesh;
        for (GEO::index_t v = 0; v < 8; ++v)
            mesh.vertices.create_vertex(GEO::vec3(v & 1, (v >> 1) & 1, v >> 2));
        constexpr GEO::index_t ring[] = {1, 3, 2, 6, 4, 5, 1};
        std::vector<double> frames;
        for (GEO::index_t i = 0; i < 6; ++i) {
            mesh.cells.create_tet(0, ring[i], ring[i + 1], 7);
            frames.insert(frames.end(), {1, 0, 0, 0, 1, 0, 0, 0, 1});
        }
        const auto source = std::make_shared<geobox::MeshObject>("cube", "", mesh);
        const auto field = std::make_shared<geobox::DirectionalObject>("axes", "", 3, frames);
        ASSERT_TRUE(field->attach_to(source, GEO::MESH_CELLS));
        geobox::ApplicationObjects scene{source, field};
        AlgoHexCoverPanel panel(scene);
        panel.selected_field_ = field;
        panel.perform(source);
        ASSERT_EQ(scene.size(), 3u) << panel.message_;
        EXPECT_EQ(scene.back()->name(), "AlgoHex CubeCover Grid (cube)");
        GEO::Attribute<GEO::vec3> uvw;
        ASSERT_TRUE(uvw.bind_if_is_defined(source->mesh().cell_corners.attributes(), "algohex_uvw"));
        for (GEO::index_t c = 0; c < uvw.size(); ++c)
            for (GEO::index_t k = 0; k < 3; ++k)
                EXPECT_NEAR(uvw[c][k], std::round(uvw[c][k]), 1e-9);
    }

    TEST(FrameFieldApplications, AlgoHexCubeCoverSuppliedFrames) {
        check_cover<AlgoHexCoverPanel>(
            "algohex_uvw", "AlgoHex CubeCover Grid (sample)", CubeCover::Mode::IntegerGridMap);
    }

    TEST(FrameFieldApplications, SingularitiesUseAttachedFieldsAndDisplayIndices) {
        struct Panel : geobox::FieldSingularitiesApplication {
            using FieldSingularitiesApplication::FieldSingularitiesApplication;
            using FieldSingularitiesApplication::perform;
            using FieldSingularitiesApplication::selected_field_;
            using FieldSingularitiesApplication::message_;
            using FieldSingularitiesApplication::include_boundary_;
        };
        for (const bool volume : {false, true}) {
            GEO::Mesh mesh;
            mesh.vertices.create_vertex(GEO::vec3(0, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(1, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(0, 1, 0));
            mesh.vertices.create_vertex(GEO::vec3(-1, 0, 0));
            mesh.vertices.create_vertex(GEO::vec3(0, -1, 0));
            if (volume) mesh.vertices.create_vertex(GEO::vec3(0, 0, 1));
            std::vector<double> vectors;
            for (GEO::index_t i = 0; i < 4; ++i) {
                const auto next = 1 + (i + 1) % 4;
                if (volume) mesh.cells.create_tet(0, 5, i + 1, next);
                else mesh.facets.create_triangle(0, i + 1, next);
                const double angle = std::numbers::pi * i / 8;
                const double x = std::cos(angle), y = std::sin(angle);
                vectors.insert(vectors.end(), {x, y, 0});
                if (volume) vectors.insert(vectors.end(), {-y, x, 0, 0, 0, 1});
            }
            const auto source = std::make_shared<geobox::MeshObject>("fan", "", mesh);
            const auto other = std::make_shared<geobox::MeshObject>("other", "", mesh);
            const auto field = std::make_shared<geobox::DirectionalObject>("turn", "", volume ? 3 : 1, vectors);
            const auto domain = volume ? GEO::MESH_CELLS : GEO::MESH_FACETS;
            geobox::ApplicationObjects scene{source, field};
            Panel panel(scene);
            panel.perform(source);
            EXPECT_EQ(scene.size(), 2u);
            ASSERT_TRUE(field->attach_to(other, domain));
            panel.selected_field_ = field;
            panel.perform(source);
            EXPECT_EQ(scene.size(), 2u);
            EXPECT_TRUE(source->visible());
            std::vector<double> constant;
            for (int i = 0; i < 4; ++i)
                constant.insert(constant.end(), vectors.begin(), vectors.begin() + (volume ? 9 : 3));
            const auto regular = std::make_shared<geobox::DirectionalObject>(
                "constant", "", volume ? 3 : 1, constant);
            ASSERT_TRUE(regular->attach_to(source, domain));
            EXPECT_TRUE(panel.include_boundary_);
            panel.include_boundary_ = false;
            panel.selected_field_ = regular;
            panel.perform(source);
            EXPECT_EQ(scene.size(), 2u);
            EXPECT_TRUE(source->visible());
            EXPECT_TRUE(regular->visible());
            EXPECT_EQ(panel.message_, "No interior singularities found.");
            panel.selected_field_ = field;
            ASSERT_TRUE(field->attach_to(source, domain));
            panel.perform(source);
            ASSERT_EQ(scene.size(), 3u) << panel.message_;
            const auto result = std::dynamic_pointer_cast<geobox::MeshObject>(scene.back());
            ASSERT_TRUE(result);
            EXPECT_EQ(result->name(), volume ? "Singular Edges (fan)" : "Singular Points (fan)");
            EXPECT_TRUE(result->visible());
            EXPECT_EQ(result->painting_mode(), geobox::PaintingMode::ATTRIBUTE);
            EXPECT_EQ(result->displayed_attribute(), volume ? "edges.singular_index" : "vertices.singular_index");
            EXPECT_EQ(source->visible(), !volume);
            EXPECT_FALSE(field->visible());
            if (!volume) EXPECT_TRUE(result->vertices_visible());
            auto& output = result->mesh();
            EXPECT_EQ(output.vertices.nb(), volume ? 2u : 1u);
            EXPECT_EQ(output.edges.nb(), volume ? 1u : 0u);
            EXPECT_EQ(output.facets.nb(), 0u);
            EXPECT_EQ(output.cells.nb(), 0u);
            GEO::Attribute<double> index(volume ? output.edges.attributes() : output.vertices.attributes(),
                                         "singular_index");
            ASSERT_EQ(index.size(), 1u);
            EXPECT_DOUBLE_EQ(index[0], 0.25);
            GEO::Attribute<GEO::index_t> source_vertex(output.vertices.attributes(), "source_vertex");
            EXPECT_EQ(source_vertex[0], 0u);
            if (volume) {
                EXPECT_EQ(source_vertex[1], 5u);
                ASSERT_TRUE(GEO::Attribute<GEO::index_t>::is_defined(output.vertices.attributes(), "is_singular", 1));
                GEO::Attribute<GEO::index_t> endpoints(output.vertices.attributes(), "is_singular");
                EXPECT_EQ(endpoints[0], 1u);
                EXPECT_EQ(endpoints[1], 1u);
                panel.include_boundary_ = true;
                panel.perform(source);
                ASSERT_EQ(scene.size(), 4u);
                const auto combined = std::dynamic_pointer_cast<geobox::MeshObject>(scene.back());
                ASSERT_TRUE(combined);
                EXPECT_EQ(combined->displayed_attribute(), "edges.singular_index");
                auto& edges = combined->mesh().edges;
                ASSERT_GT(edges.nb(), 1u);
                ASSERT_TRUE(GEO::Attribute<GEO::index_t>::is_defined(edges.attributes(), "is_boundary", 1));
                GEO::Attribute<GEO::index_t> boundary(edges.attributes(), "is_boundary");
                GEO::Attribute<double> values(edges.attributes(), "singular_index");
                GEO::index_t interior = 0;
                for (const auto e : edges) {
                    EXPECT_LE(boundary[e], 1u);
                    if (!boundary[e]) {
                        ++interior;
                        EXPECT_DOUBLE_EQ(values[e], 0.25);
                    }
                }
                EXPECT_EQ(interior, 1u);
            }
            EXPECT_EQ(source->mesh().edges.nb(), 0u);
        }
    }

    TEST(FrameFieldApplications, SingularChainEndpointsAndCycles) {
        struct Panel : geobox::FieldSingularitiesApplication {
            using FieldSingularitiesApplication::mark_chain_endpoints;
        };
        GEO::Mesh graph;
        graph.vertices.create_vertices(8);
        // A Y with a subdivided arm and a separate triangle.
        graph.edges.create_edge(0, 1);
        graph.edges.create_edge(1, 2);
        graph.edges.create_edge(2, 3);
        graph.edges.create_edge(2, 4);
        graph.edges.create_edge(5, 6);
        graph.edges.create_edge(6, 7);
        graph.edges.create_edge(7, 5);
        Panel::mark_chain_endpoints(graph);
        GEO::Attribute<GEO::index_t> singular(graph.vertices.attributes(), "is_singular");
        for (const auto v : {0u, 2u, 3u, 4u}) EXPECT_EQ(singular[v], 1u);
        for (const auto v : {1u, 5u, 6u, 7u}) EXPECT_EQ(singular[v], 0u);
    }

#ifdef GEOLIO_ENABLE_COMISO
    /// Expose the controls used by the headless panel and the failure path.
    struct NRosyPanel : geobox::NRosyFieldApplication {
        using NRosyFieldApplication::NRosyFieldApplication;
        using NRosyFieldApplication::draw_window_contents;
        using NRosyFieldApplication::perform;
        using NRosyFieldApplication::slider_width_;
        using NRosyFieldApplication::degree_;
        using NRosyFieldApplication::angle_degrees_;
        using NRosyFieldApplication::use_ldlt_;
        using NRosyFieldApplication::error_;
    };

    TEST(FrameFieldApplications, NRosyAttachesToOriginalFacetsAndPreservesFailures) {
        const auto source = make_frame_source(true);
        auto& mesh = source->mesh();
        mesh.vertices.set_single_precision();
        geobox::ApplicationObjects scene{source};
        NRosyPanel panel(scene);
        panel.perform(make_frame_source());
        EXPECT_EQ(scene.size(), 1u);
        panel.degree_ = 0;
        panel.perform(source);
        EXPECT_FALSE(panel.error_.empty());
        EXPECT_EQ(scene.size(), 1u);
        panel.degree_ = 6;
        panel.angle_degrees_ = 30;
        panel.use_ldlt_ = true;
        panel.perform(source);
        ASSERT_EQ(scene.size(), 2u) << panel.error_;
        EXPECT_TRUE(mesh.vertices.single_precision());
        const auto field = std::dynamic_pointer_cast<geobox::DirectionalObject>(scene.back());
        ASSERT_TRUE(field);
        EXPECT_EQ(field->mesh_object().lock(), source);
        EXPECT_EQ(field->subelements(), GEO::MESH_FACETS);
        ASSERT_EQ(field->nb_frames(), mesh.facets.nb());
        ASSERT_EQ(field->vectors_nb_per_element(), 6u);
        for (const auto face : mesh.facets) {
            const Eigen::Map<const Eigen::Matrix<double, 3, 6>> axes(field->frames() + 18 * face);
            for (int axis = 0; axis < 6; ++axis) {
                EXPECT_NEAR(axes.col(axis).norm(), 1.0, 1e-12);
                EXPECT_NEAR(axes.col(axis).dot(axes.col((axis + 1) % 6)), 0.5, 1e-12);
            }
        }
    }
#endif

    TEST(FrameFieldApplications, RegisteredInDirectionalMenu) {
        geobox::register_additional_Applications();
        geobox::ApplicationObjects scene;
        std::set<std::string> names;
        for (const auto& entry : geobox::BaseApplicationRegistry::instance().entries()) {
            if (entry.menu_path == std::vector<std::string>{"directional"})
                names.insert(entry.creator(entry.menu_path, scene)->application_name());
        }
#ifdef GEOLIO_ENABLE_COMISO
        EXPECT_TRUE(names.contains("N-RoSy Field"));
#else
        EXPECT_FALSE(names.contains("N-RoSy Field"));
#endif
        for (const auto* name : {"Geogram Frame Field", "Curvature Frame Field", "SH Frame Field", "AlgoHex SH Frame Field",
                                 "Field Singularities", "Streamline Tracing"})
            EXPECT_TRUE(names.contains(name)) << name;
    }

    /// Exercise automatic mesh selection and the Perform button in a headless ImGui frame.
    TEST(FrameFieldApplications, PerformButtonsCreateCellFields) {
        ImGui::CreateContext();
        ImGuiIO& io = ImGui::GetIO();
        io.DisplaySize = ImVec2(1280.f, 720.f);
        io.IniFilename = nullptr;
        io.LogFilename = nullptr;
        io.BackendFlags |= ImGuiBackendFlags_RendererHasTextures;
        const auto source = make_frame_source();
        geobox::ApplicationObjects scene{source};
        const auto click_perform = [&](auto& panel, std::size_t added = 1) {
            const auto before = scene.size();
            const auto draw = [&] {
                ImGui::NewFrame();
                ImGui::SetNextWindowPos(ImVec2(20, 20));
                ImGui::SetNextWindowSize(ImVec2(480, 580));
                ImGui::Begin(panel.application_name().c_str());
                panel.slider_width_ = 180;
                panel.draw_window_contents();
                const ImVec2 button = ImGui::GetItemRectMin();
                ImGui::End();
                ImGui::EndFrame();
                return button;
            };
            const ImVec2 button = draw();
            io.AddMousePosEvent(button.x + 8, button.y + 8);
            draw();
            io.AddMouseButtonEvent(0, true);
            draw();
            io.AddMouseButtonEvent(0, false);
            draw();
            EXPECT_EQ(scene.size(), before + added) << panel.application_name();
        };
        FramePanel<geobox::CurvatureFrameFieldApplication> curvature(scene);
        SmoothPanel smooth(scene);
        FramePanel<geobox::AlgoHexSHFrameFieldApplication> algohex(scene);
        CubeCoverPanel cover(scene);
        // With no field the selector hint must be the last item, with no controls below.
        AlgoHexCoverPanel algohex_cover(scene);
        const auto check_missing_field = [](auto& panel, const char* hint = "No `Field` object available.") {
            ImGui::NewFrame();
            ImGui::SetNextWindowSize(ImVec2(480,580));
            ImGui::Begin(panel.application_name().c_str());
            panel.slider_width_ = 180;
            panel.draw_window_contents();
            EXPECT_EQ(ImGui::GetItemRectSize().x, ImGui::CalcTextSize(hint).x);
            ImGui::End();
            ImGui::EndFrame();
        };
        struct SingularitiesPanel : geobox::FieldSingularitiesApplication {
            using FieldSingularitiesApplication::FieldSingularitiesApplication;
            using FieldSingularitiesApplication::draw_window_contents;
            using FieldSingularitiesApplication::slider_width_;
        };
        SingularitiesPanel singularities(scene);
        GridPanel grid(scene);
        check_missing_field(grid, "No matching `UVW`.");
        check_missing_field(singularities);
        check_missing_field(cover);
        check_missing_field(algohex_cover);
        EXPECT_FALSE(source->mesh().cell_corners.attributes().is_defined("algohex_uvw"));
        EXPECT_FALSE(source->mesh().cell_corners.attributes().is_defined("cubecover_uvw"));
        click_perform(smooth);
        EXPECT_EQ(scene.back()->name(), "SH Frame Field (sample)");
        check_result(scene,source,GEO::MESH_CELLS,true);
        cover.mode_ = static_cast<int>(CubeCover::Mode::Seamless);
        cover.scale_ = 3.;
        click_perform(cover);
        EXPECT_EQ(scene.back()->name(), "CubeCover Grid (sample)");
        click_perform(grid);
        EXPECT_EQ(grid.selected_uvw_.name, "cubecover_uvw");
        EXPECT_EQ(scene.back()->name(), "Integer Grid (sample)");
        // The two-tet fixture collapses under integer boundary constraints.
        algohex_cover.mode_ = static_cast<int>(CubeCover::Mode::Seamless);
        algohex_cover.scale_ = 3.;
        click_perform(algohex_cover);
        EXPECT_EQ(scene.back()->name(), "AlgoHex CubeCover Grid (sample)");
        EXPECT_TRUE(GEO::Attribute<GEO::vec3>::is_defined(
            source->mesh().cell_corners.attributes(), "algohex_uvw")) << algohex_cover.message_;
        EXPECT_TRUE(GEO::Attribute<GEO::vec3>::is_defined(
            source->mesh().cell_corners.attributes(),"cubecover_uvw")) << cover.message_;
        EXPECT_EQ(source->mesh().cells.tet_adjacent(0,3),GEO::NO_CELL);
        click_perform(curvature);
        click_perform(algohex);
#ifdef GEOLIO_ENABLE_COMISO
        scene.push_back(make_frame_source(true));
        NRosyPanel nrosy(scene);
        click_perform(nrosy);
        const auto cross = std::dynamic_pointer_cast<geobox::DirectionalObject>(scene.back());
        if (cross) {
            EXPECT_EQ(cross->vectors_nb_per_element(), 4u);
            EXPECT_EQ(cross->subelements(), GEO::MESH_FACETS);
        } else {
            ADD_FAILURE() << nrosy.error_;
        }
#endif
        ImGui::DestroyContext();
    }

    TEST(FrameFieldApplications, CurvatureUsesOriginalFacetsOrCells) {
        const auto surface = make_frame_source(true);
        const auto volume = make_frame_source();
        geobox::ApplicationObjects scene{surface, volume};
        FramePanel<geobox::CurvatureFrameFieldApplication> curvature(scene);
        ASSERT_TRUE(curvature.accepts(surface->mesh()));
        curvature.perform(surface);
        check_result(scene, surface, GEO::MESH_FACETS, false);
        curvature.perform(volume);
        check_result(scene, volume, GEO::MESH_CELLS, false);
        EXPECT_EQ(volume->mesh().facets.nb(), 0);
        EXPECT_EQ(volume->mesh().cells.tet_adjacent(0, 3), GEO::NO_CELL);
        EXPECT_EQ(scene.size(), 4);
    }

    TEST(FrameFieldApplications, BothDiscretizationsAndNativeVertexFrames) {
        const auto source = make_frame_source();
        geobox::ApplicationObjects scene{source};
        SmoothPanel smooth(scene);
        FramePanel<geobox::AlgoHexSHFrameFieldApplication> algohex(scene);
        for (const int mode : {0, 1}) {
            smooth.mode_ = mode;
            smooth.perform(source);
            check_result(scene, source, GEO::MESH_CELLS, true);
        }
        algohex.perform(source);
        check_result(scene, source, GEO::MESH_CELLS, true);
        algohex.vertices_ = true;
        algohex.perform(source);
        check_result(scene, source, GEO::MESH_VERTICES, true);
        EXPECT_EQ(scene.size(), 5);
        EXPECT_EQ(source->mesh().cells.tet_adjacent(0, 3), GEO::NO_CELL);
        EXPECT_EQ(source->mesh().facets.nb(), 0);
    }

    TEST(FrameFieldApplications, RejectsSurfacesAndFailedSolvesWithoutAddingObjects) {
        const auto source = make_frame_source();
        const auto surface = make_frame_source(true);
        geobox::ApplicationObjects scene{source, surface};
        SmoothPanel smooth(scene);
        FramePanel<geobox::AlgoHexSHFrameFieldApplication> algohex(scene);
        EXPECT_FALSE(smooth.accepts(surface->mesh()));
        EXPECT_FALSE(algohex.accepts(surface->mesh()));
        algohex.perform(surface);
        smooth.initial_weight_ = -1.;
        EXPECT_NO_THROW(smooth.perform(source));
        EXPECT_EQ(scene.size(), 2);
    }
}
