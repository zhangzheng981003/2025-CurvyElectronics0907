#include "MyTriangulation.h"

#include <OpenMesh/Core/IO/MeshIO.hh>
#include <array>
#include <list>
#include <unordered_map>
#include <unordered_set>
#include <iostream>
#include <cmath>

// ==== CGAL 2D CDT ====
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Triangulation_vertex_base_2.h>
#include <CGAL/Constrained_triangulation_face_base_2.h>
#include <CGAL/Triangulation_face_base_with_info_2.h>
#include <CGAL/Triangulation_data_structure_2.h>
#include <CGAL/Constrained_Delaunay_triangulation_2.h>
#include <CGAL/Constrained_triangulation_plus_2.h>

using VH = Mesh::VertexHandle;
using FH = Mesh::FaceHandle;
using Vec3 = OpenMesh::Vec3d;

// ---------------------- 工具：全局顶点哈希（坐标量化去重） ----------------------

struct Key3 {
    long long x, y, z;
    bool operator==(const Key3& o) const { return x == o.x && y == o.y && z == o.z; }
};
struct KeyHash {
    size_t operator()(const Key3& k) const noexcept {
        // 64-bit 混合
        size_t h = std::hash<long long>{}(k.x);
        h ^= std::hash<long long>{}(k.y) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        h ^= std::hash<long long>{}(k.z) + 0x9e3779b97f4a7c15ULL + (h << 6) + (h >> 2);
        return h;
    }
};

static inline Key3 make_key(const Vec3& p, double eps = 1e-6) {
    auto q = [&](double v)->long long { return llround(v / eps); };
    return { q(p[0]), q(p[1]), q(p[2]) };
}

// ---------------------- 工具：面局部 2D 坐标系 ----------------------

struct LocalFrame {
    Vec3 O, U, V, N; // N = normalize((p1-p0) x (p2-p0)), U = normalize(p1-p0), V = N x U
};

static inline LocalFrame make_frame(const Vec3& p0, const Vec3& p1, const Vec3& p2) {
    LocalFrame F;
    F.O = p0;
    Vec3 e1 = p1 - p0, e2 = p2 - p0;
    F.N = OpenMesh::cross(e1, e2); if (F.N.norm() > 0) F.N.normalize();
    F.U = e1; if (F.U.norm() > 0) F.U.normalize();
    F.V = OpenMesh::cross(F.N, F.U); // 与面共面
    return F;
}
static inline std::pair<double, double> to2D(const LocalFrame& F, const Vec3& P) {
    Vec3 d = P - F.O;
    return { OpenMesh::dot(d, F.U), OpenMesh::dot(d, F.V) };
}
static inline Vec3 to3D(const LocalFrame& F, double x, double y) {
    return F.O + x * F.U + y * F.V;
}

// ---------------------- CGAL CDT + domain marking ----------------------

using K2 = CGAL::Exact_predicates_inexact_constructions_kernel;

struct FaceInfo2 {
    int nesting_level = -1;
    bool in_domain() const { return nesting_level % 2 == 1; }
};

using Vb = CGAL::Triangulation_vertex_base_2<K2>;
using Fb = CGAL::Constrained_triangulation_face_base_2<K2>;
using Fbb = CGAL::Triangulation_face_base_with_info_2<FaceInfo2, K2, Fb>;
using TDS = CGAL::Triangulation_data_structure_2<Vb, Fbb>;
using Itag = CGAL::Exact_predicates_tag;
using CDT = CGAL::Constrained_Delaunay_triangulation_2<K2, TDS, Itag>;
using CDTP = CGAL::Constrained_triangulation_plus_2<CDT>;

template <class CDT_>
static void mark_domains(
    CDT_& ct,
    typename CDT_::Face_handle start,
    int index,
    std::list<typename CDT_::Face_handle>& border)
{
    if (start->info().nesting_level != -1) return;
    std::list<typename CDT_::Face_handle> Q;
    Q.push_back(start);
    while (!Q.empty()) {
        typename CDT_::Face_handle fh = Q.front(); Q.pop_front();
        if (fh->info().nesting_level == -1) {
            fh->info().nesting_level = index;
            for (int i = 0; i < 3; ++i) {
                typename CDT_::Edge e(fh, i);
                typename CDT_::Face_handle n = fh->neighbor(i);
                if (n->info().nesting_level == -1) {
                    if (ct.is_constrained(e)) border.push_back(n);
                    else Q.push_back(n);
                }
            }
        }
    }
}

template <class CDT_>
static void mark_domains(CDT_& cdt)
{
    for (auto fit = cdt.all_faces_begin(); fit != cdt.all_faces_end(); ++fit)
        fit->info().nesting_level = -1;
    std::list<typename CDT_::Face_handle> border;
    mark_domains(cdt, cdt.infinite_face(), 0, border);
    while (!border.empty()) {
        typename CDT_::Face_handle fh = border.front();
        border.pop_front();
        if (fh->info().nesting_level == -1) mark_domains(cdt, fh, 1, border);
    }
}

// ---------------------- 类实现 ----------------------

MyTriangulation::MyTriangulation(Mesh& mesh) : mesh(mesh) {}

// 用 AABB tree 把折线离散段定位到面
void MyTriangulation::geo_path_points2geodesic_path(
    std::vector<std::vector<OpenMesh::Vec3d>>& geo_path_points)
{
    // 收集三角面
    cgal_triangles.clear();
    cgal_triangles.reserve(mesh.n_faces());

    for (Mesh::FaceIter f_it = mesh.faces_begin(); f_it != mesh.faces_end(); ++f_it) {
        std::array<K::Point_3, 3> pts;
        int k = 0;
        for (auto fv_it = mesh.fv_iter(*f_it); fv_it.is_valid(); ++fv_it) {
            const auto& p = mesh.point(*fv_it);
            pts[k++] = K::Point_3(p[0], p[1], p[2]);
        }
        if (k != 3) continue;
        auto fn = mesh.calc_face_normal(*f_it);
        Vec3  fN(fn[0], fn[1], fn[2]);
        cgal_triangles.emplace_back(pts[0], pts[1], pts[2], f_it->idx(), fN);
    }

    MyTree mytree;
    if (!cgal_triangles.empty()) {
        mytree.insert(cgal_triangles.begin(), cgal_triangles.end());
        mytree.build();
        mytree.accelerate_distance_queries();
    }

    // 零段阈值
    const double eps_len = 1e-15;

    face_idx_temp.clear();
    mul_geodesic_path.clear();
    mul_geodesic_path.reserve(geo_path_points.size());

    for (auto& poly : geo_path_points) {
        if (poly.size() < 2) { mul_geodesic_path.emplace_back(); continue; }

        std::vector<Geodesic_line> segs; segs.reserve(poly.size() - 1);
        for (size_t j = 0; j + 1 < poly.size(); ++j) {
            Geodesic_line g;
            g.start_point = poly[j];
            g.end_point = poly[j + 1];
            if ((g.end_point - g.start_point).norm() < eps_len) continue;
            g.middle_point = 0.5 * (g.start_point + g.end_point);

            if (!cgal_triangles.empty()) {
                K::Point_3 q(g.middle_point[0], g.middle_point[1], g.middle_point[2]);
                auto res = mytree.closest_point_and_primitive(q);
                g.face_idx = res.second->index;
                g.face_normal = res.second->my_face_normal;
            }
            else {
                g.face_idx = -1;
                g.face_normal = Vec3(0, 0, 1);
            }
            if (g.face_idx >= 0) face_idx_temp.push_back(g.face_idx);
            segs.push_back(g);
        }
        mul_geodesic_path.push_back(std::move(segs));
    }
}

// 按面分组 + 每面一次性 CDT 分割
void MyTriangulation::embed_geodesic(std::vector<std::vector<OpenMesh::Vec3d>>& geo_path_points)
{
    geo_path_points2geodesic_path(geo_path_points);

    // 1) 将所有段按 face 分组
    std::unordered_map<int, std::vector<std::pair<Vec3, Vec3>>> constraints_per_face;
    for (auto& segs : mul_geodesic_path) {
        for (auto& g : segs) {
            if (g.face_idx < 0) continue;
            constraints_per_face[g.face_idx].push_back({ g.start_point, g.end_point });
        }
    }

    // 2) 预建 new_mesh：先复制所有旧顶点（索引对齐），再复制未命中的三角面
    new_mesh.clear();
    new_mesh.reserve(mesh.n_vertices(), mesh.n_edges(), mesh.n_faces());

    for (int i = 0; i < (int)mesh.n_vertices(); ++i) {
        VH v = mesh.vertex_handle(i);
        new_mesh.add_vertex(mesh.point(v));
    }

    std::unordered_set<int> hit_faces;
    hit_faces.reserve(constraints_per_face.size() * 2);
    for (auto& kv : constraints_per_face) hit_faces.insert(kv.first);

    for (int i = 0; i < (int)mesh.n_faces(); ++i) {
        if (hit_faces.count(i)) continue; // 被路径命中：稍后用 CDT 结果替换
        FH fh = mesh.face_handle(i);
        std::array<VH, 3> tri; int k = 0;
        for (auto fv = mesh.fv_iter(fh); fv.is_valid(); ++fv) tri[k++] = *fv;
        if (k == 3) new_mesh.add_face(tri[0], tri[1], tri[2]);
    }

    // 3) 顶点全局哈希：先把旧顶点都放进去（便于边界共享），之后新增点也放
    std::unordered_map<Key3, VH, KeyHash> Vmap;
    Vmap.reserve(mesh.n_vertices() * 2);
    const double snap_eps = 1e-6;

    for (int i = 0; i < (int)mesh.n_vertices(); ++i) {
        VH v = mesh.vertex_handle(i);
        Vec3 p = mesh.point(v);
        Vmap.emplace(make_key(p, snap_eps), new_mesh.vertex_handle(i)); // index 对齐
    }

    auto get_vh = [&](const Vec3& P)->VH {
        Key3 k = make_key(P, snap_eps);
        auto it = Vmap.find(k);
        if (it != Vmap.end()) return it->second;
        VH nv = new_mesh.add_vertex(P);
        Vmap.emplace(k, nv);
        return nv;
        };

    // 4) 按面做一次 CDT
    for (auto& kv : constraints_per_face) {
        int fid = kv.first;
        FH fh = mesh.face_handle(fid);

        // 三角面 3D 顶点与局部 2D 坐标
        std::array<VH, 3> hv;  std::array<Vec3, 3> p3;
        { int k = 0; for (auto fv = mesh.fv_iter(fh); fv.is_valid(); ++fv) { hv[k] = *fv; p3[k] = mesh.point(hv[k]); ++k; } }
        LocalFrame F = make_frame(p3[0], p3[1], p3[2]);

        // 面法向用于绕序
        Vec3 nface = OpenMesh::cross(p3[1] - p3[0], p3[2] - p3[0]);
        if (nface.norm() > 0) nface.normalize();

        // === 构建 CDT
        CDTP cdt;

        // 外边界（三条边）约束
        K2::Point_2 a(to2D(F, p3[0]).first, to2D(F, p3[0]).second);
        K2::Point_2 b(to2D(F, p3[1]).first, to2D(F, p3[1]).second);
        K2::Point_2 c(to2D(F, p3[2]).first, to2D(F, p3[2]).second);
        cdt.insert_constraint(a, b);
        cdt.insert_constraint(b, c);
        cdt.insert_constraint(c, a);

        // 内部地质线段约束（可能相交，CDTP 会自动细分）
        for (auto& seg : kv.second) {
            auto s2 = to2D(F, seg.first);
            auto e2 = to2D(F, seg.second);
            cdt.insert_constraint(K2::Point_2(s2.first, s2.second),
                K2::Point_2(e2.first, e2.second));
        }

        // 标域，只取三角域内部
        mark_domains(cdt);

        // 辅助：按面法向纠正绕序
        auto add_oriented = [&](VH a, VH b, VH c) {
            Vec3 pa = new_mesh.point(a), pb = new_mesh.point(b), pc = new_mesh.point(c);
            Vec3 n = OpenMesh::cross(pb - pa, pc - pa);
            if (OpenMesh::dot(n, nface) < 0) std::swap(b, c);
            auto fh_new = new_mesh.add_face(a, b, c);
#ifdef _DEBUG
            if (!fh_new.is_valid()) {
                std::cerr << "add_face failed at face " << fid
                    << " (complex edge/vertex)\n";
            }
#endif
            };

        // 把 CDT 内部三角形映回 3D，并加到 new_mesh
        for (auto fit = cdt.finite_faces_begin(); fit != cdt.finite_faces_end(); ++fit) {
            if (!fit->info().in_domain()) continue;
            K2::Point_2 p0 = fit->vertex(0)->point();
            K2::Point_2 p1 = fit->vertex(1)->point();
            K2::Point_2 p2 = fit->vertex(2)->point();

            Vec3 P0 = to3D(F, p0.x(), p0.y());
            Vec3 P1 = to3D(F, p1.x(), p1.y());
            Vec3 P2 = to3D(F, p2.x(), p2.y());

            VH v0 = get_vh(P0);
            VH v1 = get_vh(P1);
            VH v2 = get_vh(P2);

            // 退化滤除
            if ((new_mesh.point(v1) - new_mesh.point(v0)).norm() < 1e-14) continue;
            if ((new_mesh.point(v2) - new_mesh.point(v0)).norm() < 1e-14) continue;
            if ((OpenMesh::cross(new_mesh.point(v1) - new_mesh.point(v0),
                new_mesh.point(v2) - new_mesh.point(v0))).norm() < 1e-18) continue;

            add_oriented(v0, v1, v2);
        }
    }

    // 5) 替换原网格
    mesh = new_mesh;

    std::cout << "[embed_geodesic/CDT] vertices = " << mesh.n_vertices()
        << ", faces = " << mesh.n_faces() << ", 欧拉公式：" << mesh.n_vertices() + mesh.n_faces() - mesh.n_edges() - 2 << std::endl;

    OpenMesh::IO::write_mesh(mesh, "res.obj");
}

void MyTriangulation::judge_face_id(OpenMesh::Vec3d&, OpenMesh::Vec3d&) {
    // 若需更严格的面判定，可在此做重心坐标校验
}

void MyTriangulation::triangulate()
{
    mesh.triangulate();
    OpenMesh::IO::write_mesh(mesh, "res.obj");
}
