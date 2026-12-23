// -----------------------------------------------------------------------------
//
// SPDX-License-Identifier: Apache-2.0 WITH LLVM-exception OR LGPL-2.1-or-later
// Copyright (C) 2026 by the R3MG-C authors
//
// This file is part of the R3MG-C library.
//
// Detailed license information governing the source code
// can be found in LICENSE.md at the top level directory.
//
// -----------------------------------------------------------------------------

// Draw the figures of the README and of the documentation, as SVG files in the
// current directory. The agglomerates and their boxes are computed by the
// library. This program is not part of the build: to update the figures, run
//
//   g++ -std=c++17 -I../../include make_images.cc -o /tmp/make_images
//   /tmp/make_images
//
// in this directory.

#include <r3mgc/agglomeration/cell_based.h>
#include <r3mgc/agglomeration/point_based.h>

#include <algorithm>
#include <array>
#include <fstream>
#include <random>
#include <sstream>
#include <string>
#include <vector>

using namespace r3mgc;

using Indices = std::vector<types::global_dof_index>;



// Light and dark colors of the cells and of the agglomerates.
const std::vector<std::array<std::string, 2>> colors = {
  {{"#cfe0f3", "#2f6db0"}},
  {{"#fde0c0", "#c96a08"}},
  {{"#cfe8cc", "#3a8a35"}},
  {{"#f6cfd0", "#c23b40"}},
  {{"#dfd3ec", "#7a4fa8"}},
  {{"#cdebea", "#2a8c89"}},
  {{"#f7ebb0", "#a08500"}},
  {{"#f9d5e6", "#c0417f"}},
  {{"#dddddd", "#666666"}},
  {{"#e6d5c3", "#85603a"}},
  {{"#d5dbf7", "#4a58c0"}},
  {{"#e3f0b8", "#6d8a12"}}};



// The few SVG elements that are needed.
class Figure
{
public:
  Figure(const std::string &filename, const int width, const int height)
    : file(filename)
  {
    file << "<svg xmlns=\"http://www.w3.org/2000/svg\" viewBox=\"0 0 " << width
         << ' ' << height << "\" width=\"" << width << "\" height=\"" << height
         << "\" font-family=\"Helvetica, Arial, sans-serif\">\n"
         << "<defs><marker id=\"head\" viewBox=\"0 0 10 10\" refX=\"9\" "
            "refY=\"5\" markerWidth=\"7\" markerHeight=\"7\" orient=\"auto\">"
            "<path d=\"M0,0 L10,5 L0,10 z\" fill=\"#444\"/></marker></defs>\n"
         << "<rect width=\"" << width << "\" height=\"" << height
         << "\" fill=\"white\"/>\n";
  }

  ~Figure()
  {
    file << "</svg>\n";
  }

  void
  text(const double       x,
       const double       y,
       const std::string &content,
       const int          size   = 15,
       const std::string &style  = "",
       const std::string &anchor = "middle")
  {
    file << "<text x=\"" << x << "\" y=\"" << y << "\" font-size=\"" << size
         << "\" text-anchor=\"" << anchor << "\" " << style << '>' << content
         << "</text>\n";
  }

  void
  polygon(const std::vector<Point<2>> &points,
          const std::string           &fill,
          const std::string           &stroke,
          const double                 width = 1.5)
  {
    file << "<polygon points=\"";
    for (const auto &p : points)
      file << p[0] << ',' << p[1] << ' ';
    file << "\" fill=\"" << fill << "\" stroke=\"" << stroke
         << "\" stroke-width=\"" << width << "\"/>\n";
  }

  void
  rectangle(const Point<2>    &corner,
            const double       width,
            const double       height,
            const std::string &fill,
            const std::string &stroke,
            const std::string &style = "stroke-width=\"1.5\"")
  {
    file << "<rect x=\"" << corner[0] << "\" y=\"" << corner[1] << "\" width=\""
         << width << "\" height=\"" << height << "\" fill=\"" << fill
         << "\" stroke=\"" << stroke << "\" " << style << "/>\n";
  }

  void
  circle(const Point<2>    &center,
         const double       radius,
         const std::string &fill,
         const std::string &stroke = "none")
  {
    file << "<circle cx=\"" << center[0] << "\" cy=\"" << center[1] << "\" r=\""
         << radius << "\" fill=\"" << fill << "\" stroke=\"" << stroke
         << "\" stroke-width=\"1.5\"/>\n";
  }

  // A number inside a circle.
  void
  label(const Point<2>    &center,
        const std::size_t  number,
        const std::string &color  = "#222",
        const double       radius = 12)
  {
    circle(center, radius, "white", color);
    text(center[0],
         center[1] + 4.5,
         std::to_string(number),
         13,
         "font-weight=\"bold\" fill=\"" + color + "\"");
  }

  void
  arrow(const Point<2> &from, const Point<2> &to, const double width = 1.5)
  {
    file << "<line x1=\"" << from[0] << "\" y1=\"" << from[1] << "\" x2=\""
         << to[0] << "\" y2=\"" << to[1] << "\" stroke=\"#444\" stroke-width=\""
         << width << "\" marker-end=\"url(#head)\"/>\n";
  }

private:
  std::ofstream file;
};



const std::string bold      = "font-weight=\"bold\"";
const std::string code      = "font-family=\"Consolas, Menlo, monospace\"";
const std::string code_bold = code + " font-weight=\"bold\"";
const std::string gray      = "fill=\"#666\"";



// The mesh of the README: a square and two triangles.
const std::vector<Point<2>> vertices =
  {{0., 0.}, {1., 0.}, {2., 0.}, {0., 1.}, {1., 1.}, {2., 1.}};
const std::vector<Indices> cells = {{0, 1, 4, 3}, {1, 2, 4}, {2, 5, 4}};



// Draw an array, with the position of every entry above it.
void
draw_array(Figure                         &figure,
           const double                    x,
           const double                    y,
           const double                    width,
           const std::vector<std::string> &entries,
           const std::vector<std::string> &fill,
           const int                       size = 15)
{
  for (std::size_t i = 0; i < entries.size(); ++i)
    {
      figure.text(x + (i + 0.5) * width, y - 6, std::to_string(i), 11, gray);
      figure.rectangle(Point<2>(x + i * width, y), width, 30, fill[i], "#444");
      figure.text(x + (i + 0.5) * width, y + 20, entries[i], size, code);
    }
}



void
draw_mesh()
{
  Figure     figure("mesh.svg", 960, 400);
  const auto map = [](const Point<2> &p) {
    return Point<2>(45 + 155 * p[0], 270 - 155 * p[1]);
  };

  figure.text(200, 40, "The mesh", 18, bold);
  for (std::size_t k = 0; k < cells.size(); ++k)
    {
      std::vector<Point<2>> corners;
      Point<2>              center(0., 0.);
      for (const auto v : cells[k])
        {
          corners.push_back(map(vertices[v]));
          for (unsigned int d = 0; d < 2; ++d)
            center[d] += corners.back()[d] / cells[k].size();
        }
      figure.polygon(corners, colors[k][0], "#444");
      figure.text(center[0],
                  center[1] + 5,
                  "cell " + std::to_string(k),
                  15,
                  "font-weight=\"bold\" fill=\"" + colors[k][1] + "\"");
    }
  for (std::size_t i = 0; i < vertices.size(); ++i)
    figure.label(map(vertices[i]), i);

  const double x = 430, width = 50;
  figure.text(695, 40, "What the library receives", 18, bold);

  std::vector<std::string> entries, fill;
  for (const auto &p : vertices)
    {
      std::ostringstream coordinates;
      coordinates << '(' << p[0] << ", " << p[1] << ')';
      entries.push_back(coordinates.str());
      fill.push_back("white");
    }
  figure.text(x, 78, "vertices", 15, code_bold, "start");
  figure.text(x + 82, 78, "where every vertex is", 14, gray, "start");
  draw_array(figure, x, 105, 80, entries, fill, 14);

  entries.clear();
  fill.clear();
  std::vector<std::string> offsets = {"0"};
  std::vector<std::size_t> starts  = {0};
  figure.text(x, 180, "indices", 15, code_bold, "start");
  figure.text(x + 74, 180, "the vertices of every cell", 14, gray, "start");
  for (std::size_t k = 0; k < cells.size(); ++k)
    {
      for (const auto v : cells[k])
        {
          entries.push_back(std::to_string(v));
          fill.push_back(colors[k][0]);
        }
      figure.text(x + (starts.back() + cells[k].size() / 2.) * width,
                  203,
                  "cell " + std::to_string(k),
                  14,
                  "font-weight=\"bold\" fill=\"" + colors[k][1] + "\"");
      starts.push_back(entries.size());
      offsets.push_back(std::to_string(entries.size()));
    }
  draw_array(figure, x, 225, width, entries, fill);

  figure.text(x, 382, "offsets", 15, code_bold, "start");
  figure.text(x + 74,
              382,
              "where every cell starts in indices, and the end",
              14,
              gray,
              "start");
  for (std::size_t k = 0; k < offsets.size(); ++k)
    {
      const double left = x + std::min(starts[k] * width, 9.2 * width);
      figure.rectangle(Point<2>(left, 325),
                       width,
                       30,
                       k < cells.size() ? colors[k][0] : "white",
                       "#444");
      figure.text(left + width / 2, 345, offsets[k], 15, code);
      const double tip = x + starts[k] * width;
      figure.arrow(Point<2>(left + width / 2, 325),
                   Point<2>(k < cells.size() ? tip + width / 2 : tip, 258));
    }
}



// The support points of three spaces on the same mesh.
void
draw_dofs()
{
  Figure figure("dofs.svg", 960, 290);

  const std::array<std::string, 3> titles = {
    {"Linear, continuous", "Quadratic, continuous", "Linear, discontinuous"}};
  const std::array<std::string, 3> subtitles = {
    {"6 DoFs: one per vertex",
     "15 DoFs: vertices, edges, center of the square",
     "10 DoFs: every cell has its own"}};

  for (unsigned int panel = 0; panel < 3; ++panel)
    {
      const auto map = [&](const Point<2> &p) {
        return Point<2>(35 + 320 * panel + 125 * p[0], 220 - 125 * p[1]);
      };
      figure.text(160 + 320 * panel, 35, titles[panel], 17, bold);
      figure.text(160 + 320 * panel, 58, subtitles[panel], 13, gray);

      std::size_t n_points = 0;
      for (std::size_t k = 0; k < cells.size(); ++k)
        {
          Point<2> center(0., 0.);
          for (const auto v : cells[k])
            for (unsigned int d = 0; d < 2; ++d)
              center[d] += vertices[v][d] / cells[k].size();

          std::vector<Point<2>> corners, inner;
          for (const auto v : cells[k])
            {
              const auto &p = vertices[v];
              corners.push_back(map(p));
              const double s = 0.62;
              inner.push_back(
                map(Point<2>(center[0] + s * (p[0] - center[0]),
                             center[1] + s * (p[1] - center[1]))));
            }
          figure.polygon(corners, colors[k][0], "#444");
          if (panel == 2)
            for (const auto &p : inner)
              figure.label(p, n_points++, colors[k][1], 10.5);
        }
      if (panel == 2)
        continue;

      std::vector<Point<2>> points = vertices;
      if (panel == 1)
        points.insert(points.end(),
                      {{0.5, 0.},
                       {1.5, 0.},
                       {0., 0.5},
                       {1., 0.5},
                       {2., 0.5},
                       {0.5, 1.},
                       {1.5, 1.},
                       {1.5, 0.5},
                       {0.5, 0.5}});
      for (std::size_t i = 0; i < points.size(); ++i)
        figure.label(map(points[i]), i, i < 6 ? "#222" : "#2f6db0", 11);
    }
  figure.text(480,
              272,
              "In the discontinuous space the points are drawn inside their "
              "cell to tell them apart: their real position is the vertex.",
              13,
              gray);
}



// Bilinear elements on 12 x 12 quadrilaterals with displaced vertices.
FineMesh<2>
make_grid()
{
  const unsigned int n = 12;
  FineMesh<2>        mesh;
  std::mt19937_64    generator(3);
  for (unsigned int v = 0; v < (n + 1) * (n + 1); ++v)
    {
      Point<2> p(v % (n + 1), v / (n + 1));
      for (unsigned int d = 0; d < 2; ++d)
        {
          if (p[d] > 0. && p[d] < n)
            p[d] += 0.4 * ((generator() >> 11) * 0x1.0p-53 - 0.5);
          p[d] /= n;
        }
      mesh.vertices.push_back(p);
    }
  Indices indices;
  for (unsigned int j = 0; j < n; ++j)
    for (unsigned int i = 0; i < n; ++i)
      for (const unsigned int v : {0u, 1u, n + 2, n + 1})
        indices.push_back(j * (n + 1) + i + v);
  mesh.cell_vertices       = Connectivity(indices, 4);
  mesh.support_points      = mesh.vertices;
  mesh.cell_support_points = mesh.cell_vertices;
  return mesh;
}



// The agglomerate that owns every fine support point.
std::vector<std::size_t>
owners(const MultilevelTransfers<2> &transfers)
{
  const SparseMatrix      &P = transfers.prolongations.back();
  std::vector<std::size_t> result(P.m());
  for (std::size_t i = 0; i < result.size(); ++i)
    result[i] = P.get_sparsity_pattern().row(i)[0] / 4;
  return result;
}



// Draw the boxes of a level. If they overlap, they are easier to distinguish
// if they are slightly smaller.
template <typename MapType>
void
draw_boxes(Figure                            &figure,
           const MapType                     &map,
           const std::vector<BoundingBox<2>> &boxes,
           const bool                         draw_nodes)
{
  const double inset = draw_nodes ? 4 : 0;
  for (std::size_t k = 0; k < boxes.size(); ++k)
    {
      const auto  &corners = boxes[k].get_boundary_points();
      const auto   a = map(corners.first), b = map(corners.second);
      const auto  &color = colors[k % colors.size()];
      const double left = a[0] + inset, right = b[0] - inset;
      const double top = b[1] + inset, bottom = a[1] - inset;
      figure.rectangle(Point<2>(left, top),
                       right - left,
                       bottom - top,
                       draw_nodes ? color[0] : "none",
                       color[1],
                       draw_nodes ?
                         "stroke-width=\"2\" fill-opacity=\"0.6\"" :
                         "stroke-width=\"2.5\" stroke-dasharray=\"7,4\"");
      if (draw_nodes)
        for (const double x : {left, right})
          for (const double y : {top, bottom})
            figure.circle(Point<2>(x, y), 4.5, color[1]);
    }
}



template <typename MapType>
void
draw_cells(Figure                         &figure,
           const MapType                  &map,
           const FineMesh<2>              &mesh,
           const std::vector<std::string> &fill)
{
  for (std::size_t k = 0; k < mesh.cell_vertices.n_cells(); ++k)
    {
      std::vector<Point<2>> corners;
      for (const auto v : mesh.cell_vertices.cell(k))
        corners.push_back(map(mesh.vertices[v]));
      figure.polygon(corners, fill[k], "#888", 1);
    }
}



void
draw_agglomeration()
{
  const FineMesh<2>             mesh = make_grid();
  const AgglomerationParameters parameters(2, 1, 2);
  Figure                        figure("agglomeration.svg", 960, 440);

  // The agglomerate of every cell is not part of the result of the library:
  // build the tree as build_cell_based_transfers() does.
  std::vector<BoxAndIndex<2>> cell_boxes;
  for (std::size_t k = 0; k < mesh.cell_vertices.n_cells(); ++k)
    {
      std::vector<Point<2>> corners;
      for (const auto v : mesh.cell_vertices.cell(k))
        corners.push_back(mesh.vertices[v]);
      cell_boxes.emplace_back(BoundingBox<2>(corners), k);
    }
  const auto tree =
    pack_rtree(cell_boxes,
               boost::geometry::index::dynamic_rstar(parameters.rtree_M,
                                                     parameters.rtree_m));
  const RTreeHierarchy     hierarchy(tree);
  const unsigned int       level = coarsest_tree_level(hierarchy, parameters);
  std::vector<std::string> fill(cell_boxes.size());
  for (std::size_t a = 0; a < hierarchy.n_nodes(level); ++a)
    for (const auto k : hierarchy.agglomerate(level, a))
      fill[k] = colors[a % colors.size()][0];

  {
    const auto map = [](const Point<2> &p) {
      return Point<2>(60 + 350 * p[0], 420 - 350 * p[1]);
    };
    const auto transfers =
      build_cell_based_transfers(mesh, FineSpaceType::continuous, parameters);
    figure.text(235, 30, "Cell-based", 18, bold);
    figure.text(235, 52, "the agglomerates are groups of cells", 14, gray);
    draw_cells(figure, map, mesh, fill);
    draw_boxes(figure, map, transfers.boxes[0], false);
  }
  {
    const auto map = [](const Point<2> &p) {
      return Point<2>(550 + 350 * p[0], 420 - 350 * p[1]);
    };
    const auto transfers =
      build_point_based_transfers(mesh.support_points, parameters);
    figure.text(725, 30, "Point-based", 18, bold);
    figure.text(725, 52, "the agglomerates are groups of points", 14, gray);
    draw_boxes(figure, map, transfers.boxes[0], false);
    const auto owner = owners(transfers);
    for (std::size_t i = 0; i < owner.size(); ++i)
      figure.circle(map(mesh.support_points[i]),
                    5,
                    colors[owner[i] % colors.size()][1]);
  }
}



void
draw_prolongations()
{
  const FineMesh<2> mesh = make_grid();
  const auto        transfers =
    build_cell_based_transfers(mesh,
                               FineSpaceType::continuous,
                               AgglomerationParameters(3, 1, 2));
  Figure figure("prolongations.svg", 960, 400);

  const std::array<std::string, 3> titles = {
    {"Level 0 (coarsest)", "Level 1", "Your discretization"}};
  for (unsigned int l = 0; l < 3; ++l)
    {
      const auto map = [&](const Point<2> &p) {
        return Point<2>(30 + 345 * l + 210 * p[0], 285 - 210 * p[1]);
      };
      const double x = 135 + 345 * l;
      figure.text(x, 35, titles[l], 18, bold);
      if (l < 2)
        {
          figure.text(x,
                      58,
                      std::to_string(transfers.boxes[l].size()) +
                        " boxes, 4 DoFs each",
                      14,
                      gray);
          draw_boxes(figure, map, transfers.boxes[l], true);
        }
      else
        {
          figure.text(x, 58, "one DoF per vertex", 14, gray);
          draw_cells(figure, map, mesh, std::vector<std::string>(144, "white"));
          for (const auto &p : mesh.support_points)
            figure.circle(map(p), 3.5, "#222");
        }

      const std::size_t n_dofs =
        l < 2 ? transfers.prolongations[l].n() : transfers.prolongations[1].m();
      figure.text(x, 318, std::to_string(n_dofs) + " DoFs", 16, bold);
      if (l < 2)
        {
          const SparseMatrix &P = transfers.prolongations[l];
          figure.arrow(Point<2>(x + 122, 180), Point<2>(x + 222, 180), 3);
          figure.text(x + 172,
                      165,
                      "P" + std::string(l == 0 ? "&#x2080;" : "&#x2081;"),
                      20,
                      bold);
          figure.text(x + 172,
                      205,
                      std::to_string(P.m()) + " &#xd7; " +
                        std::to_string(P.n()),
                      14,
                      gray);
        }
    }
  figure.text(480,
              355,
              "prolongations[0] = P&#x2080;,  prolongations[1] = P&#x2081;",
              15,
              code);
  figure.text(480,
              382,
              "rows: DoFs of the finer level, columns: DoFs of the coarser "
              "level",
              14,
              gray);
}



int
main()
{
  draw_mesh();
  draw_dofs();
  draw_agglomeration();
  draw_prolongations();
}
