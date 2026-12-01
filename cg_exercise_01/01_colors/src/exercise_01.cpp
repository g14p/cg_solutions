#include <cglib/colors/cmf.h>
#include <cglib/colors/convert.h>
#include <cglib/colors/exercise.h>

#include <cglib/core/glheaders.h>
#include <cglib/core/glmstream.h>

#include <cglib/core/assert.h>
// #include <iostream>

/*
 * Draw the given vertices directly as GL_TRIANGLES.
 * For each vertex, also set the corresponding color.
 */
void draw_triangles(std::vector<glm::vec3> const &vertices,
                    std::vector<glm::vec3> const &colors) {
  cg_assert(vertices.size() == colors.size());
  cg_assert(vertices.size() % 3 == 0);

  glBegin(GL_TRIANGLES);
  for (long unsigned int i = 0; i < vertices.size(); i++) {
    glm::vec3 color = colors[i];
    glm::vec3 vertex = vertices[i];
    glColor3fv(&color[0]);
    glVertex3fv(&vertex[0]);
  }
  glEnd();
}

/*
 * Generate a regular grid of resolution N*N (2*N*N triangles) in the xy-plane
 * (z=0). Store the grid in vertex-index form.
 *
 * The vertices of the triangles should be in counter clock-wise order.
 *
 * The grid must fill exactly the square [0, 1]x[0, 1], and must
 * be generated as an Indexed Face Set (Shared Vertex representation).
 *
 * The first vertex should be at position (0,0,0) and the last
 * vertex at position (1,1,0)
 *
 * An example for N = 3:
 *
 *   ^
 *   |  ----------
 *   |  |\ |\ |\ |
 *   |  | \| \| \|
 *   |  ----------
 *   |  |\ |\ |\ |
 * y |  | \| \| \|
 *   |  ----------
 *   |  |\ |\ |\ |
 *   |  | \| \| \|
 *   |  ----------
 *   |
 *   |-------------->
 *          x
 *
 */
void generate_grid(std::uint32_t N, std::vector<glm::vec3> *vertices,
                   std::vector<glm::uvec3> *indices) {
  cg_assert(N >= 1);
  cg_assert(vertices);
  cg_assert(indices);
  vertices->clear();
  indices->clear();

  // Generate all grid points. (row j and col i)
  for (unsigned long int j = 0; j < N + 1; j++) {
    for (unsigned long int i = 0; i < N + 1; i++) {
      double x_location = (double)i / (double)N;
      double y_location = (double)j / (double)N;
      glm::vec3 vertex = glm::vec3(x_location, y_location, 0.0);
      vertices->push_back(vertex);
    }
  }

  // Indices are of type uvec3 so each one stands for a whole triplet /
  // dreiangle

  // Generate the indices to sort the grid points into triangles
  for (unsigned int j = 0; j < N; j++) {
    for (unsigned int i = 0; i < N; i++) {
      int one_up = N + 1;
      int one_right = 1;
      int base = one_up * j + one_right * i;
      glm::uvec3 lower_triangle(base, base + one_right, base + one_up);
      glm::uvec3 upper_triangle(base + one_up, base + one_right,
                                base + one_up + one_right);
      indices->push_back(lower_triangle);
      indices->push_back(upper_triangle);
    }
  }
}

/*
 * Draw the given vertices as indexed GL_TRIANGLES using glDrawElements.
 * For each vertex, also set the corresponding color.
 * TODO chill a but
 * Don't forget to enable the correct client states. After drawing
 * the triangles, you need to disable the client states again.
 */
void draw_indexed_triangles(std::vector<glm::vec3> const &vertices,
                            std::vector<glm::vec3> const &colors,
                            std::vector<glm::uvec3> const &indices) {
  cg_assert(vertices.size() == colors.size());

  glEnableClientState(GL_VERTEX_ARRAY);
  glEnableClientState(GL_COLOR_ARRAY);

  glVertexPointer(3, GL_FLOAT, 0, vertices.data());
  glColorPointer(3, GL_FLOAT, 0, colors.data());

  // draw'em
  glDrawElements(GL_TRIANGLES, indices.size() * 3, GL_UNSIGNED_INT,
                 indices.data());

  glEnableClientState(GL_VERTEX_ARRAY);
  glEnableClientState(GL_COLOR_ARRAY);
}

/*
 * Generate a triangle strip with N segments (2*N triangles)
 * in the xy plane (z=0).
 *
 * The vertices of the triangles should be in counter clock-wise order.
 *
 * The triangle strip must fill exactly the square [0, 1]x[0, 1].
 *
 * The first vertex should be at position (0,1,0) and the last
 * vertex at position (1,0,0)
 *
 * An example for N = 3:
 *
 *   ^
 *   |  ----------
 *   |  | /| /| /|
 * y |  |/ |/ |/ |
 *   |  ----------
 *   |
 *   |-------------->
 *           x
 *
 */
void generate_strip(std::uint32_t N, std::vector<glm::vec3> *vertices) {
  cg_assert(N >= 1);
  cg_assert(vertices);
  vertices->clear();

  for (int i = 0; i < N + 1; i++) {

    glm::vec3 uppr_vtx = glm::vec3((float)i / N, 1.0, 0.0);
    std::cout << "upper: " << uppr_vtx << std::endl;
    vertices->push_back(uppr_vtx);

    glm::vec3 lowr_vtx = glm::vec3((float)i / N, 0.0, 0.0);
    std::cout << "lower: " << uppr_vtx << std::endl;
    vertices->push_back(lowr_vtx);
  }
}

/*
 * Draw the given vertices as a triangle strip.
 * For each vertex, also set the corresponding color.
 */
void draw_triangle_strip(std::vector<glm::vec3> const &vertices,
                         std::vector<glm::vec3> const &colors) {
  cg_assert(vertices.size() == colors.size());

  glBegin(GL_TRIANGLE_STRIP);

  for (int i = 0; i < vertices.size(); i++) {
    glm::vec3 clr = colors[i];
    glm::vec3 vtx = vertices[i];
    glColor3fv(&clr[0]);
    glVertex3fv(&vtx[0]);
  }
  glEnd();
}

/*
 * Integrate the given piecewise linear function
 * using trapezoidal integration.
 *
 * The function is given at points
 *     x[0], ..., x[N]
 * and its corresponding values are
 *     y[0], ..., y[N]
 */
float integrate_trapezoidal_student(std::vector<float> const &x,
                                    std::vector<float> const &y) {
  cg_assert(x.size() == y.size());
  cg_assert(x.size() > 1);

  double area = 0;
  for (int i = 0; i < x.size(); i++) {
    area += (x[i + 1] - x[i]) / 2 * (y[i] + y[i + 1]);
  }
  std::cout << "the area integrated is : " << area << std::endl;
  return area;
}

/*
 * Convert the given spectrum to RGB using your
 * implementation of integrate_trapezoidal(...)
 *
 * The color matching functions and the wavelengths
 * for which they are given can be found in
 *     cglib/colors/cmf.h
 * and
 *     cglib/src/colors/cmf.cpp
 *
 * The wavelengths corresponding to the spectral values
 * given in spectrum are defined in cmf::wavelengths
 */
glm::vec3 spectrum_to_rgb(std::vector<float> const &spectrum) {
  cg_assert(spectrum.size() == cmf::wavelengths.size());

  for (int i = 0; i < spectrum.size(); i++) {
    // pass
  }

  // x = int spectrum ( l ) * x ( l ) d l

  double x = integrate_trapezoidal_student(spectrum wavelength

      return glm::vec3(0.4);
}
// CG_REVISION 1a959d5c03dc7dc8e3a9c13373bcf7e71e5701bf
