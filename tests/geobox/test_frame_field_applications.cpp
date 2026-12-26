#include <geolio/geobox/application/register_applications.h>
#include <gtest/gtest.h>
#include <set>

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
        GEO::Attribute<double> uvw;
        uvw.create_vector_attribute(mesh.cell_corners.attributes(), "test_uvw", 3);
        // A translated chart contained strictly within one lattice cell is empty.
        for (const auto t : mesh.cells) {
            for (GEO::index_t i = 0; i < 4; ++i) {
                const auto& p = mesh.vertices.point(mesh.cells.vertex(t, i));
                for (GEO::index_t k = 0; k < 3; ++k)
                    uvw[3 * mesh.cells.corner(t, i) + k] = 0.5 + 0.1 * p[k];
            }
        }
        EXPECT_FALSE(panel.make_grid(mesh, uvw, "empty"));
        // Only the origin is integral. Every outgoing edge has three positive components.
        for (const auto t : mesh.cells)
            for (GEO::index_t k = 0; k < 3; ++k)
                uvw[3 * mesh.cells.corner(t, 0) + k] = 0.;
        const auto points = panel.make_grid(mesh, uvw, "points");
        ASSERT_TRUE(points);
        EXPECT_EQ(points->mesh().vertices.nb(), 2u);
        EXPECT_EQ(points->mesh().edges.nb(), 0u);
        EXPECT_EQ(points->displayed_attribute(), "vertices.is_grid_point");
    }

    TEST(FrameFieldApplications, ParametrizationMenu) {
        geobox::register_additional_Applications();
        geobox::ApplicationObjects scene;
        std::set<std::string> expected{"CubeCover", "AlgoHex CubeCover"};
#ifdef GEOLIO_ENABLE_MIQ
        expected.insert("Mixed Integer Quadrangulation");
#endif
        for (const auto& entry : geobox::BaseApplicationRegistry::instance().entries()) {
            const auto name = entry.creator(entry.menu_path, scene)->application_name();
            if (name == "CubeCover" || name == "AlgoHex CubeCover" || name == "Mixed Integer Quadrangulation") {
                EXPECT_EQ(entry.menu_path, std::vector<std::string>{"parametrization"}) << name;
                EXPECT_EQ(expected.erase(name), 1u) << name;
            }
        }
        EXPECT_TRUE(expected.empty());
    }

    template <class Panel>
    void check_cover(
        const char* attribute,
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
        ASSERT_TRUE(GEO::Attribute<double>::is_defined(attributes,attribute,3)) << panel.message_;
        GEO::Attribute<double> output(attributes,attribute);
        EXPECT_NEAR(output[3]-output[0],2.,1e-12);
        EXPECT_NEAR(output[7]-output[1],2.,1e-12);
        EXPECT_NEAR(output[11]-output[2],2.,1e-12);
        ASSERT_EQ(scene.size(), 4u);
        const auto grid = std::dynamic_pointer_cast<geobox::MeshObject>(scene.back());
        ASSERT_TRUE(grid);
        EXPECT_EQ(grid->name(), panel.application_name() + " Grid (sample)");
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
        output.fill(42.);
        panel.selected_field_.reset();
        panel.perform(source);
        for (GEO::index_t i=0; i<24; ++i) EXPECT_EQ(output[i],42.);
        const auto bad = std::make_shared<geobox::DirectionalObject>("bad","",3,std::vector<double>(18));
        ASSERT_TRUE(bad->attach_to(source,GEO::MESH_CELLS));
        panel.selected_field_ = bad;
        panel.perform(source);
        EXPECT_FALSE(panel.message_.empty());
        for (GEO::index_t i=0; i<24; ++i) EXPECT_EQ(output[i],42.);
        EXPECT_EQ(scene.size(), 4u);
        EXPECT_EQ(scene.back(), grid);
    }

    TEST(FrameFieldApplications, CubeCoverSuppliedFrames) {
        check_cover<CubeCoverPanel>("cubecover_uvw", CubeCover::Mode::IntegerGridMap);
    }

    TEST(FrameFieldApplications, AlgoHexCubeCoverSuppliedFrames) {
        check_cover<AlgoHexCoverPanel>("algohex_uvw", CubeCover::Mode::Seamless);
    }

    TEST(FrameFieldApplications, RegisteredInDirectionalMenu) {
        geobox::register_additional_Applications();
        geobox::ApplicationObjects scene;
        std::set<std::string> names;
        for (const auto& entry : geobox::BaseApplicationRegistry::instance().entries()) {
            if (entry.menu_path == std::vector<std::string>{"directional"})
                names.insert(entry.creator(entry.menu_path, scene)->application_name());
        }
        for (const auto* name : {"Geogram Frame Field", "Curvature Frame Field", "SH Frame Field", "AlgoHex SH Frame Field",
                                 "Streamline Tracing"})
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
        const auto check_missing_field = [](auto& panel) {
            ImGui::NewFrame();
            ImGui::SetNextWindowSize(ImVec2(480,580));
            ImGui::Begin(panel.application_name().c_str());
            panel.slider_width_ = 180;
            panel.draw_window_contents();
            EXPECT_EQ(ImGui::GetItemRectSize().x, ImGui::CalcTextSize("No `Field` object available.").x);
            ImGui::End();
            ImGui::EndFrame();
        };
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
        algohex_cover.scale_ = 3.;
        click_perform(algohex_cover);
        EXPECT_EQ(scene.back()->name(), "AlgoHex CubeCover Grid (sample)");
        EXPECT_TRUE(GEO::Attribute<double>::is_defined(
            source->mesh().cell_corners.attributes(), "algohex_uvw", 3)) << algohex_cover.message_;
        EXPECT_TRUE(GEO::Attribute<double>::is_defined(
            source->mesh().cell_corners.attributes(),"cubecover_uvw",3)) << cover.message_;
        EXPECT_EQ(source->mesh().cells.tet_adjacent(0,3),GEO::NO_CELL);
        click_perform(curvature);
        click_perform(algohex);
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
