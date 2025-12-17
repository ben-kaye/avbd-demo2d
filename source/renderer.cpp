/*
 * Modern OpenGL Renderer Implementation
 */

#include "renderer.h"
#include <iostream>
#include <cmath>

// Global renderer instance
Renderer *g_Renderer = nullptr;

// ============================================================================
// SHADER SOURCE CODE
// ============================================================================

#ifdef __EMSCRIPTEN__
#define GLSL_VERSION "#version 300 es\nprecision highp float;\n"
#else
#define GLSL_VERSION "#version 330 core\n"
#endif

static const char *meshVertexShader = GLSL_VERSION R"(
layout(location = 0) in vec3 aPosition;
layout(location = 1) in vec3 aNormal;

uniform mat4 uMVP;
uniform mat4 uModel;
uniform mat3 uNormalMatrix;

out vec3 vWorldPos;
out vec3 vNormal;

void main() {
    vec4 worldPos = uModel * vec4(aPosition, 1.0);
    vWorldPos = worldPos.xyz;
    vNormal = normalize(uNormalMatrix * aNormal);
    gl_Position = uMVP * vec4(aPosition, 1.0);
}
)";

static const char *meshFragmentShader = GLSL_VERSION R"(
in vec3 vWorldPos;
in vec3 vNormal;

uniform vec3 uLightPos;
uniform vec3 uLightAmbient;
uniform vec3 uLightDiffuse;
uniform vec3 uObjectColor;
uniform vec3 uCameraPos;

out vec4 fragColor;

void main() {
    vec3 N = normalize(vNormal);
    vec3 L = normalize(uLightPos - vWorldPos);

    // Ambient
    vec3 ambient = uLightAmbient * uObjectColor;

    // Diffuse
    float diff = max(dot(N, L), 0.0);
    vec3 diffuse = diff * uLightDiffuse * uObjectColor;

    // Specular (Blinn-Phong)
    vec3 V = normalize(uCameraPos - vWorldPos);
    vec3 H = normalize(L + V);
    float spec = pow(max(dot(N, H), 0.0), 32.0);
    vec3 specular = spec * uLightDiffuse * 0.3;

    vec3 result = ambient + diffuse + specular;
    fragColor = vec4(result, 1.0);
}
)";

static const char *lineVertexShader = GLSL_VERSION R"(
layout(location = 0) in vec3 aPosition;
layout(location = 1) in vec3 aColor;

uniform mat4 uMVP;

out vec3 vColor;

void main() {
    vColor = aColor;
    gl_Position = uMVP * vec4(aPosition, 1.0);
}
)";

static const char *lineFragmentShader = GLSL_VERSION R"(
in vec3 vColor;
out vec4 fragColor;

void main() {
    fragColor = vec4(vColor, 1.0);
}
)";

// ============================================================================
// MATRIX UTILITIES
// ============================================================================

static Matrix4f perspective(float fovDegrees, float aspect, float nearZ, float farZ)
{
    float tanHalfFov = std::tan(fovDegrees * 0.5f * M_PI / 180.0f);
    Matrix4f result = Matrix4f::Zero();
    result(0, 0) = 1.0f / (aspect * tanHalfFov);
    result(1, 1) = 1.0f / tanHalfFov;
    result(2, 2) = -(farZ + nearZ) / (farZ - nearZ);
    result(2, 3) = -2.0f * farZ * nearZ / (farZ - nearZ);
    result(3, 2) = -1.0f;
    return result;
}

static Matrix4f lookAt(const Vector3f &eye, const Vector3f &target, const Vector3f &up)
{
    Vector3f f = (target - eye).normalized();
    Vector3f r = f.cross(up).normalized();
    Vector3f u = r.cross(f);

    Matrix4f result = Matrix4f::Identity();
    result(0, 0) = r.x();
    result(0, 1) = r.y();
    result(0, 2) = r.z();
    result(1, 0) = u.x();
    result(1, 1) = u.y();
    result(1, 2) = u.z();
    result(2, 0) = -f.x();
    result(2, 1) = -f.y();
    result(2, 2) = -f.z();
    result(0, 3) = -r.dot(eye);
    result(1, 3) = -u.dot(eye);
    result(2, 3) = f.dot(eye);
    return result;
}

// ============================================================================
// RENDERER IMPLEMENTATION
// ============================================================================

Renderer::Renderer()
    : meshProgram(0), lineProgram(0), meshVAO(0), meshVBO(0), lineVAO(0), lineVBO(0),
      viewMatrix(Matrix4f::Identity()), projMatrix(Matrix4f::Identity()), vpMatrix(Matrix4f::Identity()),
      cameraPos(Vector3f::Zero()), lightPos(Vector3f(10, 50, 30)),
      lightAmbient(Vector3f(0.2f, 0.2f, 0.2f)), lightDiffuse(Vector3f(1, 1, 1))
{
}

Renderer::~Renderer()
{
    shutdown();
}

GLuint Renderer::compileShader(GLenum type, const char *source)
{
    GLuint shader = glCreateShader(type);
    glShaderSource(shader, 1, &source, nullptr);
    glCompileShader(shader);

    GLint success;
    glGetShaderiv(shader, GL_COMPILE_STATUS, &success);
    if (!success)
    {
        char infoLog[512];
        glGetShaderInfoLog(shader, 512, nullptr, infoLog);
        std::cerr << "Shader compilation error: " << infoLog << std::endl;
        glDeleteShader(shader);
        return 0;
    }
    return shader;
}

GLuint Renderer::linkProgram(GLuint vertShader, GLuint fragShader)
{
    GLuint program = glCreateProgram();
    glAttachShader(program, vertShader);
    glAttachShader(program, fragShader);
    glLinkProgram(program);

    GLint success;
    glGetProgramiv(program, GL_LINK_STATUS, &success);
    if (!success)
    {
        char infoLog[512];
        glGetProgramInfoLog(program, 512, nullptr, infoLog);
        std::cerr << "Program linking error: " << infoLog << std::endl;
        glDeleteProgram(program);
        return 0;
    }
    return program;
}

bool Renderer::createShaders()
{
    // Mesh shader
    GLuint meshVert = compileShader(GL_VERTEX_SHADER, meshVertexShader);
    GLuint meshFrag = compileShader(GL_FRAGMENT_SHADER, meshFragmentShader);
    if (!meshVert || !meshFrag)
        return false;

    meshProgram = linkProgram(meshVert, meshFrag);
    glDeleteShader(meshVert);
    glDeleteShader(meshFrag);
    if (!meshProgram)
        return false;

    // Get mesh uniform locations
    meshLoc_MVP = glGetUniformLocation(meshProgram, "uMVP");
    meshLoc_Model = glGetUniformLocation(meshProgram, "uModel");
    meshLoc_NormalMatrix = glGetUniformLocation(meshProgram, "uNormalMatrix");
    meshLoc_LightPos = glGetUniformLocation(meshProgram, "uLightPos");
    meshLoc_LightAmbient = glGetUniformLocation(meshProgram, "uLightAmbient");
    meshLoc_LightDiffuse = glGetUniformLocation(meshProgram, "uLightDiffuse");
    meshLoc_ObjectColor = glGetUniformLocation(meshProgram, "uObjectColor");
    meshLoc_CameraPos = glGetUniformLocation(meshProgram, "uCameraPos");

    // Line shader
    GLuint lineVert = compileShader(GL_VERTEX_SHADER, lineVertexShader);
    GLuint lineFrag = compileShader(GL_FRAGMENT_SHADER, lineFragmentShader);
    if (!lineVert || !lineFrag)
        return false;

    lineProgram = linkProgram(lineVert, lineFrag);
    glDeleteShader(lineVert);
    glDeleteShader(lineFrag);
    if (!lineProgram)
        return false;

    // Get line uniform locations
    lineLoc_MVP = glGetUniformLocation(lineProgram, "uMVP");

    return true;
}

void Renderer::createBuffers()
{
    // Mesh VAO/VBO
    glGenVertexArrays(1, &meshVAO);
    glGenBuffers(1, &meshVBO);

    glBindVertexArray(meshVAO);
    glBindBuffer(GL_ARRAY_BUFFER, meshVBO);

    // Position attribute (location 0)
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex), (void *)offsetof(MeshVertex, position));
    glEnableVertexAttribArray(0);

    // Normal attribute (location 1)
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(MeshVertex), (void *)offsetof(MeshVertex, normal));
    glEnableVertexAttribArray(1);

    // Line VAO/VBO
    glGenVertexArrays(1, &lineVAO);
    glGenBuffers(1, &lineVBO);

    glBindVertexArray(lineVAO);
    glBindBuffer(GL_ARRAY_BUFFER, lineVBO);

    // Position attribute (location 0)
    glVertexAttribPointer(0, 3, GL_FLOAT, GL_FALSE, sizeof(LineVertex), (void *)offsetof(LineVertex, position));
    glEnableVertexAttribArray(0);

    // Color attribute (location 1)
    glVertexAttribPointer(1, 3, GL_FLOAT, GL_FALSE, sizeof(LineVertex), (void *)offsetof(LineVertex, color));
    glEnableVertexAttribArray(1);

    glBindVertexArray(0);
}

bool Renderer::init()
{
#if !defined(__APPLE__) && !defined(__EMSCRIPTEN__)
    // Initialize GLEW on non-Apple platforms
    glewExperimental = GL_TRUE;
    GLenum err = glewInit();
    if (err != GLEW_OK)
    {
        std::cerr << "GLEW init error: " << glewGetErrorString(err) << std::endl;
        return false;
    }
#endif

    if (!createShaders())
    {
        std::cerr << "Failed to create shaders" << std::endl;
        return false;
    }

    createBuffers();

    // Enable depth testing
    glEnable(GL_DEPTH_TEST);

    return true;
}

void Renderer::shutdown()
{
    if (meshProgram)
    {
        glDeleteProgram(meshProgram);
        meshProgram = 0;
    }
    if (lineProgram)
    {
        glDeleteProgram(lineProgram);
        lineProgram = 0;
    }
    if (meshVAO)
    {
        glDeleteVertexArrays(1, &meshVAO);
        meshVAO = 0;
    }
    if (meshVBO)
    {
        glDeleteBuffers(1, &meshVBO);
        meshVBO = 0;
    }
    if (lineVAO)
    {
        glDeleteVertexArrays(1, &lineVAO);
        lineVAO = 0;
    }
    if (lineVBO)
    {
        glDeleteBuffers(1, &lineVBO);
        lineVBO = 0;
    }
}

void Renderer::beginFrame(int width, int height)
{
    glViewport(0, 0, width, height);
    glClearColor(0.2f, 0.22f, 0.25f, 1.0f);
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glEnable(GL_DEPTH_TEST);
    glEnable(GL_CULL_FACE);
    glCullFace(GL_BACK);
}

void Renderer::setCamera(const Vector3f &eye, const Vector3f &target, const Vector3f &up)
{
    cameraPos = eye;
    viewMatrix = lookAt(eye, target, up);
    vpMatrix = projMatrix * viewMatrix;
}

void Renderer::setProjection(float fovDegrees, float aspect, float nearZ, float farZ)
{
    projMatrix = perspective(fovDegrees, aspect, nearZ, farZ);
    vpMatrix = projMatrix * viewMatrix;
}

void Renderer::setLight(const Vector3f &position, const Vector3f &ambient, const Vector3f &diffuse)
{
    lightPos = position;
    lightAmbient = ambient;
    lightDiffuse = diffuse;
}

void Renderer::drawMesh(const std::vector<MeshVertex> &vertices, const Matrix4f &modelMatrix, const Vector3f &color)
{
    if (vertices.empty())
        return;

    glUseProgram(meshProgram);

    // Calculate matrices
    Matrix4f mvp = vpMatrix * modelMatrix;
    Matrix3f normalMatrix = modelMatrix.block<3, 3>(0, 0).inverse().transpose();

    // Set uniforms
    glUniformMatrix4fv(meshLoc_MVP, 1, GL_FALSE, mvp.data());
    glUniformMatrix4fv(meshLoc_Model, 1, GL_FALSE, modelMatrix.data());
    glUniformMatrix3fv(meshLoc_NormalMatrix, 1, GL_FALSE, normalMatrix.data());
    glUniform3fv(meshLoc_LightPos, 1, lightPos.data());
    glUniform3fv(meshLoc_LightAmbient, 1, lightAmbient.data());
    glUniform3fv(meshLoc_LightDiffuse, 1, lightDiffuse.data());
    glUniform3fv(meshLoc_ObjectColor, 1, color.data());
    glUniform3fv(meshLoc_CameraPos, 1, cameraPos.data());

    // Upload and draw
    glBindVertexArray(meshVAO);
    glBindBuffer(GL_ARRAY_BUFFER, meshVBO);
    glBufferData(GL_ARRAY_BUFFER, vertices.size() * sizeof(MeshVertex), vertices.data(), GL_DYNAMIC_DRAW);
    glDrawArrays(GL_TRIANGLES, 0, (GLsizei)vertices.size());

    glBindVertexArray(0);
}

void Renderer::drawLines(const std::vector<LineVertex> &vertices, float lineWidth)
{
    if (vertices.empty())
        return;

    glUseProgram(lineProgram);
    glUniformMatrix4fv(lineLoc_MVP, 1, GL_FALSE, vpMatrix.data());

    glLineWidth(lineWidth);

    glBindVertexArray(lineVAO);
    glBindBuffer(GL_ARRAY_BUFFER, lineVBO);
    glBufferData(GL_ARRAY_BUFFER, vertices.size() * sizeof(LineVertex), vertices.data(), GL_DYNAMIC_DRAW);
    glDrawArrays(GL_LINES, 0, (GLsizei)vertices.size());

    glLineWidth(1.0f);
    glBindVertexArray(0);
}

void Renderer::drawPoints(const std::vector<LineVertex> &vertices, float pointSize)
{
    if (vertices.empty())
        return;

    glUseProgram(lineProgram);
    glUniformMatrix4fv(lineLoc_MVP, 1, GL_FALSE, vpMatrix.data());

#ifndef __EMSCRIPTEN__
    glPointSize(pointSize);
#endif

    glBindVertexArray(lineVAO);
    glBindBuffer(GL_ARRAY_BUFFER, lineVBO);
    glBufferData(GL_ARRAY_BUFFER, vertices.size() * sizeof(LineVertex), vertices.data(), GL_DYNAMIC_DRAW);
    glDrawArrays(GL_POINTS, 0, (GLsizei)vertices.size());

#ifndef __EMSCRIPTEN__
    glPointSize(1.0f);
#endif
    glBindVertexArray(0);
}
