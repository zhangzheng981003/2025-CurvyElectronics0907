#pragma once

#include <vector>
#include "../MeshViewer/MeshDefinition.h"
#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Polygon_mesh_processing/triangulate_faces.h>
#include <CGAL/boost/graph/graph_traits_PolyMesh_ArrayKernelT.h>

// Mesh ���ͣ�PolyMesh��֧�ֶ���Σ�
#include <OpenMesh/Core/Mesh/PolyMesh_ArrayKernelT.hh>
#include <cmath>

#include <CGAL/Exact_predicates_inexact_constructions_kernel.h>
#include <CGAL/Simple_cartesian.h>
#include <CGAL/AABB_tree.h>
#include <CGAL/AABB_traits.h>
#include <CGAL/AABB_triangle_primitive.h>

#include <CGAL/Polygon_mesh_processing/corefinement.h>
#include <CGAL/Surface_mesh.h>
#include <CGAL/squared_distance_3.h>

#include <Eigen/Core>  
#include <Eigen/Dense>  
using namespace Eigen;
using PolyMesh = OpenMesh::PolyMesh_ArrayKernelT<>;
using PVH = PolyMesh::VertexHandle;
using PEH = PolyMesh::EdgeHandle;
using PHH = PolyMesh::HalfedgeHandle;
using PFH = PolyMesh::FaceHandle;
using Vec3 = OpenMesh::Vec3d;

using K = typename CGAL::Simple_cartesian<double>;
//using FT = typename K::FT;
//using Ray = typename K::Ray_3;
//using Line = typename K::Line_3;
//using Segment = typename K::Segment_3;
//using Point = typename K::Point_3;
//using Triangle = typename K::Triangle_3;
//typedef K::Plane_3 Plane;
using namespace std;
typedef std::vector<K::Triangle_3>::iterator Iterator_;
typedef CGAL::AABB_triangle_primitive<K, Iterator_> Primitive_;//1.
typedef CGAL::AABB_traits<K, Primitive_> AABB_triangle_traits_;
typedef CGAL::AABB_tree<AABB_triangle_traits_> Tree;
struct MyTriangle : public K::Triangle_3 {
	using Base = K::Triangle_3;

	// Ĭ��/�̳й���
	MyTriangle() : Base(K::Point_3(), K::Point_3(), K::Point_3()) {}

	// ���� + ������Ϣ
	MyTriangle(const K::Point_3& p0,
		const K::Point_3& p1,
		const K::Point_3& p2,
		int idx,
		const Vec3& n)
		: Base(p0, p1, p2), index(idx), my_face_normal(n) {
	}

	// ������������ + ������Ϣ
	MyTriangle(const Base& tri, int idx, const Vec3& n)
		: Base(tri), index(idx), my_face_normal(n) {
	}

	int  index = -1;
	Vec3 my_face_normal;  // ��� Vec3 ���� CGAL::Vector_3��ȷ���ɿ���
};

typedef CGAL::Surface_mesh< K::Point_3> PolygonMesh;
typedef std::vector<MyTriangle>::iterator Iterator;
typedef CGAL::AABB_triangle_primitive<K, Iterator> Primitive;//1.
typedef CGAL::AABB_traits<K, Primitive> AABB_triangle_traits;
typedef CGAL::AABB_tree<AABB_triangle_traits> MyTree;

class MyTriangulation
{
public:
	struct Geodesic_line
	{
		OpenMesh::Vec3d start_point;
		OpenMesh::Vec3d end_point;
		OpenMesh::Vec3d middle_point;
		int start_point_idx;
		int end_point_idx;
		int face_idx;
		Vec3 face_normal;
	};

	struct Geodesic_path
	{
		vector<Geodesic_line> gline_tmp;
	};

	/*
	struct Vh_dist
	{
		VH v;
		double dist = 0.0;
	};
	*/

	static bool cmp_bigger(const pair<VH, double>& a, const pair<VH, double>& b)
	{
		return a.second < b.second;
	}

	MyTriangulation(Mesh& mesh);

	void geo_path_points2geodesic_path(std::vector<std::vector<OpenMesh::Vec3d>>& geo_path_points);

	void embed_geodesic(std::vector<std::vector<OpenMesh::Vec3d>>& geo_path_points);
	void judge_face_id(OpenMesh::Vec3d& p1, OpenMesh::Vec3d& p2);

	void triangulate();

private:
	Mesh& mesh;
	Mesh new_mesh;
	std::vector<int> face_idx_temp;
	std::vector<MyTriangle> cgal_triangles;
	std::vector<vector<Geodesic_line>> mul_geodesic_path;
};