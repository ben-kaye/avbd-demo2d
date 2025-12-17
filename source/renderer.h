/*
 * Modern OpenGL Renderer
 * Uses OpenGL 3.3 core profile with shaders, VBOs, and VAOs
 */

#pragma once

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <vector>

#ifdef __APPLE__
#ifndef GL_SILENCE_DEPRECATION
#define GL_SILENCE_DEPRECATION
#endif
#include <OpenGL/gl3.h>
#elif defined(__EMSCRIPTEN__)
#include <GLES3/gl3.h>
#else
#include <GL/glew.h>
#endif

using namespace Eigen;

struct MeshVertex
{
    Vector3f position;
    Vector3f normal;
};

struct LineVertex
{
    Vector3f position;
    Vector3f color;
};

class Renderer
{
public:
    Renderer();
    ~Renderer();

    bool init();
    void shutdown();

    // Per-frame setup
    void beginFrame(int width, int height);
    void setCamera(const Vector3f &eye, const Vector3f &target, const Vector3f &up);
    void setProjection(float fovDegrees, float aspect, float nearZ, float farZ);
    void setLight(const Vector3f &position, const Vector3f &ambient, const Vector3f &diffuse);

    // Drawing functions
    void drawMesh(const std::vector<MeshVertex> &vertices, const Matrix4f &modelMatrix, const Vector3f &color);
    void drawLines(const std::vector<LineVertex> &vertices, float lineWidth = 1.0f);
    void drawPoints(const std::vector<LineVertex> &vertices, float pointSize = 1.0f);

    // Getters for camera info (needed by shaders)
    const Vector3f &getCameraPos() const { return cameraPos; }

private:
    // Shader programs
    GLuint meshProgram;
    GLuint lineProgram;

    // Uniform locations (mesh shader)
    GLint meshLoc_MVP;
    GLint meshLoc_Model;
    GLint meshLoc_NormalMatrix;
    GLint meshLoc_LightPos;
    GLint meshLoc_LightAmbient;
    GLint meshLoc_LightDiffuse;
    GLint meshLoc_ObjectColor;
    GLint meshLoc_CameraPos;

    // Uniform locations (line shader)
    GLint lineLoc_MVP;

    // VAO/VBO for dynamic geometry
    GLuint meshVAO, meshVBO;
    GLuint lineVAO, lineVBO;

    // Current matrices
    Matrix4f viewMatrix;
    Matrix4f projMatrix;
    Matrix4f vpMatrix;

    // Camera position (for specular lighting)
    Vector3f cameraPos;

    // Light state
    Vector3f lightPos;
    Vector3f lightAmbient;
    Vector3f lightDiffuse;

    // Helper functions
    GLuint compileShader(GLenum type, const char *source);
    GLuint linkProgram(GLuint vertShader, GLuint fragShader);
    bool createShaders();
    void createBuffers();
};

// Global renderer instance
extern Renderer *g_Renderer;
