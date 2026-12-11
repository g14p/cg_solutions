#include <iostream>

void draw() {
  glBegin(GL_POLYGON);
  glVertex3f(0.2, 0.2, 0.0);
  glVertex3f(0.7, 0.2, 0.0);
  glVertex3f(0.7, 0.7, 0.0);
  glVertex3f(0.2, 0.7, 0.0);
  glEnd();
}

int main() {
  std::cout << "HelloWorld" << std::endl;

  // TODO Init a window!

  glClear(GL_COLOR_BUFFER_BIT);
  glColor3f(1.0, 1.0, 1.0);
  glOrtho(0.0, 1.0, 0.0, 1.0, -1.0, 1.0);
  draw();
  glEnd();
  glFlush();

  // TODO update window check events!
  return 0;
}
