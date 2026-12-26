//
// Created by huangcanjia <huangcanjia0214@gmail.com> on 2026/10/27.
// Copyright (c) 2026 Graphics@XMU (https://graphics.xmu.edu.cn). All rights reserved.
//
#include "streamline_tracing.h"
#include <geogram/basic/geometry_nd.h>
#include <random>

namespace geolio
{
    void StreamlineTracer::set_initial_points(
        const GEO::index_t points_nb,
        const double* points
        ) {
        assert(points_nb > 0);

        points_nb_ = points_nb;
        traced_times_ = 0;

        traced_points_.resize(points_nb_);
        for (GEO::index_t v = 0; v < points_nb_; ++v) {
            auto& tp = traced_points_[v];
            tp.point[0] = points[3*v];
            tp.point[1] = points[3*v+1];
            tp.point[2] = points[3*v+2];
        }

        initialize_points_locate_element();
    }

    void StreamlineTracer::trace(
        const GEO::index_t iterations
        ) {
        assert(iterations > 0);

        GEO::index_t begin_idx = traced_points_.size();
        traced_points_.resize(traced_points_.size() + points_nb_*iterations);
        for (GEO::index_t iter = 0; iter < iterations; ++iter) {
            for (GEO::index_t v = 0; v < points_nb_; ++v) {
                auto& tp = traced_points_[begin_idx+v];

                /* Trace */
                trace_point(v, tp.point, tp.element, tp.local_idx);
            }

            begin_idx += points_nb_;
            ++traced_times_;
        }
    }

    void StreamlineTracer::append_tracing_points_to_mesh(
        GEO::Mesh& mesh,
        GEO::Attribute<GEO::index_t>* mesh_v_tracing_times,
        GEO::Attribute<GEO::index_t>* mesh_e_point_idx
        ) const {
        if (mesh.vertices.dimension() < 3)
            mesh.vertices.set_dimension(3);

        GEO::index_t new_v = mesh.vertices.create_vertices(points_nb_*(traced_times_+1));
        GEO::index_t new_e = mesh.edges.create_edges(points_nb_*traced_times_);

        if (mesh_v_tracing_times != nullptr) {
            assert(mesh_v_tracing_times->is_bound());
            assert(mesh_v_tracing_times->size() == mesh.vertices.nb());
        }
        if (mesh_e_point_idx != nullptr) {
            assert(mesh_e_point_idx->is_bound());
            assert(mesh_e_point_idx->size() == mesh.edges.nb());
        }

        for (GEO::index_t v = 0; v < points_nb_; ++v) {
            for (GEO::index_t n = 0; n < traced_times_+1; ++n) {
                const auto& tp = traced_points_[points_nb_*n + v];
                mesh.vertices.point(new_v+n) = tp.point;

                if (mesh_v_tracing_times != nullptr)
                    (*mesh_v_tracing_times)[new_v+n] = n;

                if (n < traced_times_) {
                    mesh.edges.set_vertex(new_e, 0, new_v+n);
                    mesh.edges.set_vertex(new_e, 1, new_v+n+1);

                    if (mesh_e_point_idx != nullptr)
                        (*mesh_e_point_idx)[new_e] = v;

                    ++new_e;
                }
            }
            new_v += traced_times_+1;
        }
    }

    GEO::vec3 StreamlineTracer::get_point_direction(
        const GEO::index_t v,
        const GEO::vec3* normal
        ) {
        assert(v < points_nb_);
        assert(N_ > 0);
        assert(mesh_element_direction_.is_bound());
        assert(mesh_element_direction_.dimension() == 3*N_);

        const auto& current = traced_points_[points_nb_ * traced_times_ + v];
        if (current.element == GEO::NO_INDEX)
            return {0, 0, 0};

        const double* axes = mesh_element_direction_.data() + std::size_t{3} * N_ * current.element;
        const bool initial = traced_times_ == 0;
        GEO::vec3 motion(0, 0, 0);
        if (!initial && N_ > 1)
            motion = get_moving_direction(traced_points_[points_nb_ * (traced_times_ - 1) + v], current);

        GEO::vec3 selected(0, 0, 0);
        GEO::index_t valid = 0;
        double best_alignment = -1.;
        for (GEO::index_t n = 0; n < N_; ++n) {
            GEO::vec3 direction(axes + 3 * n);
            // Project before selection so the surface normal cannot win a draw.
            if (normal)
                direction -= GEO::dot(direction, *normal) * *normal;
            const double length = GEO::length(direction);
            if (!(length >= 1e-10) || !std::isfinite(length))
                continue;
            if (N_ == 1)
                return direction;

            if (initial) {
                // Reservoir sampling gives every usable axis equal probability,
                // independently of its length, without allocating a candidate list.
                ++valid;
                if (valid == 1 || std::uniform_int_distribution<GEO::index_t>(1, valid)(generator) == 1)
                    selected = direction;
            } else {
                // Frame axes may be permuted or reversed between adjacent elements.
                const double alignment = GEO::dot(motion, direction) / length;
                if (std::abs(alignment) > best_alignment) {
                    best_alignment = std::abs(alignment);
                    selected = alignment < 0 ? -direction : direction;
                }
            }
        }
        if (initial && valid && std::bernoulli_distribution(.5)(generator))
            return -selected;
        return selected;
    }

    GEO::vec3 StreamlineTracer::get_moving_direction(
        const TracingPoint& tp0,
        const TracingPoint& tp1
        ) const {
        return tp1.point - tp0.point;
    }

    /* ============================================================================================================= */

    void StreamlineSurficialTracer::set_per_vertex_directions(
        const GEO::index_t N,
        const double* directions
        ) {
        throw std::logic_error("TODO"); // TODO
    }

    void StreamlineSurficialTracer::set_per_facet_directions(
        const GEO::index_t N,
        const double* directions
        ) {
        assert(N > 0);

        N_ = N;

        if (mesh_element_direction_.is_bound() && mesh_element_direction_.dimension() != 3*N_)
            mesh_element_direction_.destroy();
        if (!mesh_element_direction_.is_bound())
            mesh_element_direction_.create_vector_attribute(mesh_.facets.attributes(), attribute_id_+":direction", 3*N_);

        std::ranges::copy_n(directions, 3*N_*mesh_.facets.nb(), mesh_element_direction_.data());
    }

    GEO::vec3 StreamlineSurficialTracer::get_moving_direction(
        const TracingPoint& tp0,
        const TracingPoint& tp1
        ) const {
        const GEO::vec3 moving_dir = tp1.point - tp0.point;

        const GEO::index_t f_prev = tp0.element;
        const GEO::index_t f_cur = tp1.element;
        if (f_prev == GEO::NO_FACET || f_cur == GEO::NO_FACET || f_prev == f_cur)
            return moving_dir;

        /* Both traced points lie in the facet of tp0: the step of tp0 left that facet through
         * the edge that now holds tp1.point, so the chord is a direction of the plane of the
         * previous facet. The directions it is compared to, however, are tangent to the current
         * facet, and the two planes coincide only if the facets are coplanar. Fold the previous
         * facet onto the current one (a rotation around their shared edge, which is parallel to
         * the cross product of the two facet normals) and take the chord in that unfolded plane,
         * so that a bent surface does not make the chord point away from the direction the
         * streamline actually follows. */
        const GEO::vec3 n_prev = mesh_f_unit_normal_[f_prev];
        const GEO::vec3 n_cur = mesh_f_unit_normal_[f_cur];

        const GEO::vec3 fold_axis = GEO::cross(n_prev, n_cur);
        const double sin_fold = GEO::length(fold_axis);
        if (sin_fold < 1e-10) // the two facets are coplanar -> the chord is already in the plane
            return moving_dir;

        /* Rodrigues' rotation of the chord by the dihedral angle between the two facets, around
         * their shared edge: the rotation that brings n_prev onto n_cur, hence the plane of the
         * previous facet onto the plane of the current one. */
        const double cos_fold = GEO::dot(n_prev, n_cur);
        const GEO::vec3 axis = fold_axis / sin_fold;
        return cos_fold*moving_dir
               + sin_fold*GEO::cross(axis, moving_dir)
               + (1.0-cos_fold)*GEO::dot(axis, moving_dir)*axis;
    }

    void StreamlineSurficialTracer::smooth(
        const GEO::index_t iterations,
        const double damping,
        const bool constraint_on_surface
        ) {
        assert(iterations > 0);
        if (traced_times_ < 2)
            return;
        if (std::abs(damping-1) < 1e-10)
            return;

        auto new_traced_points = traced_points_; // pre-allocated
        for (GEO::index_t iter = 0; iter < iterations; ++iter) {
            for (GEO::index_t v = 0; v < points_nb_; ++v) {
                for (GEO::index_t n = 1; n < traced_times_; ++n) {
                    const auto& prev_p = traced_points_[points_nb_*(n-1) + v].point;
                    const auto& cur_p  = traced_points_[points_nb_*n     + v].point;
                    const auto& next_p = traced_points_[points_nb_*(n+1) + v].point;

                    auto& new_tp = new_traced_points[points_nb_*n + v];
                    auto& p = new_tp.point;
                    const auto& loc_f = new_tp.element;
                    const auto& loc_lv = new_tp.local_idx;

                    if (constraint_on_surface && loc_f != GEO::NO_FACET) {
                        assert(loc_f < mesh_.facets.nb());

                        if (loc_lv != GEO::NO_INDEX) {
                            assert(loc_lv < 3);
                            const auto& ep0 = mesh_.facets.point(loc_f, loc_lv);
                            const auto& ep1 = mesh_.facets.point(loc_f, (loc_lv+1)%3);
                            GEO::vec3 edge = ep1-ep0;
                            if (const double edge_length = GEO::length(edge);
                                edge_length < 1e-10) // degenerate
                                p = ep0;
                            else {
                                edge /= edge_length;

                                const double u0 = GEO::dot(prev_p-ep0, edge);
                                const double v0 = GEO::length(prev_p-ep0 - u0*edge);
                                const double u1 = GEO::dot(next_p-ep0, edge);
                                const double v1 = GEO::length(next_p-ep0 - u1*edge);
                                if (const double w = v0+v1;
                                    std::abs(w) < 1e-10) // degenerate to projection
                                    p = ep0 + std::clamp(0.5*(u0+u1), 0.0, edge_length) * edge;
                                else {
                                    if (const double t = (u0*v1 + u1*v0) / w;
                                    t < 1e-10)
                                        p = ep0;
                                    else if (t > edge_length-1e-10)
                                        p = ep1;
                                    else
                                        p = ep0 + t*edge;
                                }
                            }
                        }
                        else {
                            p = 0.5*(prev_p + next_p) ;

                            GEO::vec3 closest_p;
                            double lambda0, lambda1, lambda2;
                            GEO::Geom::point_triangle_squared_distance(
                                p,
                                mesh_.facets.point(loc_f, 0), mesh_.facets.point(loc_f, 1), mesh_.facets.point(loc_f, 2),
                                closest_p,
                                lambda0, lambda1, lambda2);
                            p = closest_p;
                        }
                    }
                    else
                        p = 0.5*(prev_p + next_p);

                    p = (1-damping)*p + damping*cur_p;
                }
            }

            traced_points_.swap(new_traced_points);
        }

        initialize_points_locate_element();
    }

    void StreamlineSurficialTracer::initialize_points_locate_element(
        ) {
        for (GEO::index_t v = 0; v < points_nb_; ++v) {
            auto& tp = traced_points_[v];

            double sq_dist;
            GEO::vec3 nearest_p;
            const GEO::index_t nearest_f = mesh_AABB_.nearest_facet(tp.point, nearest_p, sq_dist);

            tp.point = nearest_p; // snap onto the surface
            if (tp.element != nearest_f) {
                tp.element = nearest_f;
                tp.local_idx = GEO::NO_INDEX;
            }
        }
    }

    void StreamlineSurficialTracer::trace_point(
        const GEO::index_t v,
        GEO::vec3& next_point,
        GEO::index_t& next_element,
        GEO::index_t& next_local_idx
        ) {
        assert(v < points_nb_);

        const auto& tp = traced_points_[points_nb_*traced_times_ + v];
        const auto& p0 = tp.point;

        /* Init */
        next_point[0] = p0[0];
        next_point[1] = p0[1];
        next_point[2] = p0[2];
        next_element = GEO::NO_FACET;
        next_local_idx = GEO::NO_INDEX;

        const auto& loc_f = tp.element;
        const auto& loc_lv = tp.local_idx;
        if (loc_f == GEO::NO_FACET)
            return;
        assert(loc_f < mesh_.facets.nb());

        /* Compute tangential direction */
        GEO::vec3 d = get_point_direction(v, &mesh_f_unit_normal_[loc_f]);
        const double d_norm = GEO::length(d);
        if (d_norm < 1e-10) // cannot find a valid direction!
            return;
        d /= d_norm;

        /* Find intersecting edge: the first one met ahead of p0. An intersection behind
         * p0 (t <= 0) is not an exit, and neither is the edge p0 already lies on, which
         * is where the previous step left it. */
        double max_t = -std::numeric_limits<double>::max();
        GEO::index_t max_lv = GEO::NO_INDEX;
        for (GEO::index_t lv = 0; lv < 3; ++lv) {
            if (lv == loc_lv)
                continue;

            const auto& ep0 = mesh_.facets.point(loc_f, lv);
            const auto& ep1 = mesh_.facets.point(loc_f, (lv+1)%3);
            const GEO::vec3 edge = ep1-ep0;

            const double s_d = GEO::dot(GEO::cross(edge, d), mesh_f_unit_normal_[loc_f]);
            if (std::abs(s_d) < 1e-10) // edge is parallel to d -> skip this edge
                continue;

            const double t = GEO::dot(GEO::cross(p0-ep0, edge), mesh_f_unit_normal_[loc_f]) / s_d;
            if (t < 0) // behind p0
                continue;

            /* The ray meets the line supporting this edge: reject the hit if it falls
             * outside the edge itself. */
            if (const double s = GEO::dot(GEO::cross(p0-ep0, d), mesh_f_unit_normal_[loc_f]) / s_d;
                s < -1e-10 || s > 1.0+1e-10)
                continue;

            if (t > max_t) {
                max_t = t;
                max_lv = lv;
            }
        }
        if (max_lv == GEO::NO_INDEX) // the direction leads out of this facet, no exit ahead
            return;

        /* Output */
        const GEO::vec3 p1 = p0+max_t*d;
        next_point[0] = p1[0];
        next_point[1] = p1[1];
        next_point[2] = p1[2];
        next_element = mesh_.facets.adjacent(loc_f, max_lv);
        if (next_element != GEO::NO_FACET)
            next_local_idx = mesh_.facets.find_vertex(next_element, mesh_.facets.vertex(loc_f, (max_lv+1)%3));
    }

    /* ============================================================================================================= */

    void StreamlineVolumetricTracer::set_per_vertex_directions(
        const GEO::index_t N,
        const double* directions
        ) {
        throw std::logic_error("TODO"); // TODO
    }

    void StreamlineVolumetricTracer::set_per_cell_directions(
        const GEO::index_t N,
        const double* directions
        ) {
        assert(N > 0);

        N_ = N;

        if (mesh_element_direction_.is_bound() && mesh_element_direction_.dimension() != 3*N_)
            mesh_element_direction_.destroy();
        if (!mesh_element_direction_.is_bound())
            mesh_element_direction_.create_vector_attribute(mesh_.cells.attributes(), attribute_id_+":direction", 3*N_);

        std::ranges::copy_n(directions, 3*N_*mesh_.cells.nb(), mesh_element_direction_.data());
    }

    void StreamlineVolumetricTracer::smooth(
        const GEO::index_t iterations,
        const double damping
        ) {
        assert(iterations > 0);
        if (traced_times_ < 2)
            return;
        if (std::abs(damping-1) < 1e-10)
            return;

        auto new_traced_points = traced_points_; // pre-allocated
        for (GEO::index_t iter = 0; iter < iterations; ++iter) {
            for (GEO::index_t v = 0; v < points_nb_; ++v) {
                for (GEO::index_t n = 1; n < traced_times_; ++n) {
                    const auto& prev_p = traced_points_[points_nb_*(n-1) + v].point;
                    const auto& cur_p = traced_points_[points_nb_*n + v].point;
                    const auto& next_p = traced_points_[points_nb_*(n+1) + v].point;

                    new_traced_points[points_nb_*n + v].point = (1-damping) * 0.5*(prev_p + next_p) + damping * cur_p;
                }
            }

            traced_points_.swap(new_traced_points);
        }

        initialize_points_locate_element();
    }

    void StreamlineVolumetricTracer::initialize_points_locate_element(
        ) {
        for (GEO::index_t v = 0; v < points_nb_; ++v) {
            auto& tp = traced_points_[v];

            if (const GEO::index_t containing_c = mesh_AABB_.containing_tet(tp.point);
                tp.element != containing_c) {
                tp.element = containing_c;
                tp.local_idx = GEO::NO_INDEX;
            }
        }
    }

    void StreamlineVolumetricTracer::trace_point(
        const GEO::index_t v,
        GEO::vec3& next_point,
        GEO::index_t& next_element,
        GEO::index_t& next_local_idx
        ) {
        assert(v < points_nb_);

        const auto& tp = traced_points_[points_nb_*traced_times_ + v];
        const auto& p0 = tp.point;

        /* Init */
        next_point[0] = p0[0];
        next_point[1] = p0[1];
        next_point[2] = p0[2];
        next_element = GEO::NO_CELL;
        next_local_idx = GEO::NO_INDEX;

        const auto& loc_c = tp.element;
        const auto& loc_lf = tp.local_idx;
        if (loc_c == GEO::NO_CELL)
            return;
        assert(loc_c < mesh_.cells.nb());

        /* Compute direction */
        GEO::vec3 d = get_point_direction(v);
        const double d_norm = GEO::length(d);
        if (d_norm < 1e-10) // cannot find a valid direction!
            return;
        d /= d_norm;

        /* Find intersecting edge */
        double max_t = -std::numeric_limits<double>::max();
        GEO::index_t max_lf = GEO::NO_INDEX;
        for (GEO::index_t lf = 0; lf < 4; ++lf) {
            if (lf == loc_lf)
                continue;

            const auto& fp0 = mesh_.vertices.point(mesh_.cells.facet_vertex(loc_c, lf, 0));
            const auto& fp1 = mesh_.vertices.point(mesh_.cells.facet_vertex(loc_c, lf, 1));
            const auto& fp2 = mesh_.vertices.point(mesh_.cells.facet_vertex(loc_c, lf, 2));
            const auto E1 = fp1-fp0;
            const auto E2 = fp2-fp0;
            const auto T = p0-fp0;
            const auto P = GEO::cross(d, E2);
            const auto det = GEO::dot(E1, P);
            if (std::abs(det) < 1e-10) // d is parallel to this facet, skip
                continue;
            const auto Q = GEO::cross(T, E1);

            const auto u0 = GEO::dot(T, P) / det;
            const auto u1 = GEO::dot(d, Q) / det;
            if (u0 < 0 || u1 < 0 || u0+u1 > 1) // intersecting point is not located on this facet
                continue;

            const auto t = GEO::dot(E2, Q) / det;
            if (t < 0) // behind p0
                continue;
            
            if (t > max_t) {
                max_t = t;
                max_lf = lf;
            }
        }
        if (max_lf == GEO::NO_INDEX) // the direction leads out of this facet, no exit ahead
            return;

        /* Output */
        const GEO::vec3 p1 = p0+max_t*d;
        next_point[0] = p1[0];
        next_point[1] = p1[1];
        next_point[2] = p1[2];
        next_element = mesh_.cells.adjacent(loc_c, max_lf);
        if (next_element != GEO::NO_CELL)
            next_local_idx = mesh_.cells.find_tet_facet(
                next_element,
                mesh_.cells.facet_vertex(loc_c, max_lf, 2),
                mesh_.cells.facet_vertex(loc_c, max_lf, 1),
                mesh_.cells.facet_vertex(loc_c, max_lf, 0));
    }
}
