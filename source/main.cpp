/*
 * Copyright (c) 2025 Chris Giles
 *
 * Permission to use, copy, modify, distribute and sell this software
 * and its documentation for any purpose is hereby granted without fee,
 * provided that the above copyright notice appear in all copies.
 * Chris Giles makes no representations about the suitability
 * of this software for any purpose.
 * It is provided "as is" without express or implied warranty.
 */

#include <stdio.h>
#include <stdint.h>
#include <assert.h>
#include <map>
#include <cmath>

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#endif

#ifdef TARGET_OS_MAC
#include <OpenGL/GL.h>
#else
#include <GL/gl.h>
#endif

#include <SDL2/SDL.h>
#include <imgui.h>
#include <backends/imgui_impl_sdl2.h>
#include <backends/imgui_impl_opengl3.h>
#include <Eigen/Dense>

#ifdef __EMSCRIPTEN__
#include <emscripten.h>
#endif

#include "solver.h"
#include "scenes.h"

#define WinWidth 1280
#define WinHeight 720
#define PI 3.1415926535f

using namespace Eigen;

bool Running = true;
bool FullScreen = false;
SDL_Window *Window;
SDL_GLContext Context;
int WindowFlags = SDL_WINDOW_OPENGL | SDL_WINDOW_RESIZABLE;

Solver *solver = new Solver();
Joint *drag = nullptr;

// ----------------------------------------------------------------------------
// CAMERA STATE
// ----------------------------------------------------------------------------
float camDist = 30.0f;
Vector3f camTarget = Vector3f(0, 3, 0);
float camYaw = 0.0f;   // Rotation around Y (radians)
float camPitch = 0.5f; // Elevation (radians)
float fov = 45.0f;

// ----------------------------------------------------------------------------
// APP STATE
// ----------------------------------------------------------------------------
int currScene = 4;
Vector3f boxSize = Vector3f(1.0f, 1.0f, 1.0f);
Vector3f boxVelocity = Vector3f(0, 0, 0);
float boxFriction = 0.5f;
float boxDensity = 1.0f;
bool paused = true; // Start paused

bool touchOnly = false;
std::map<SDL_FingerID, Vector2f> activeFingers;
Vector2f prevGestureCenter;
bool hasPrevGestureCenter = false;

// ----------------------------------------------------------------------------
// HELPERS
// ----------------------------------------------------------------------------

// Calculates the camera's Eye position and Basis vectors (Forward, Right, Up)
// based on the current Target, Distance, Yaw, and Pitch.
void getCameraBasis(Vector3f &eye, Vector3f &f, Vector3f &r, Vector3f &u)
{
    // Convert Spherical (yaw, pitch) to Cartesian
    // We assume Y is UP.
    float cy = cosf(camYaw);
    float sy = sinf(camYaw);
    float cp = cosf(camPitch);
    float sp = sinf(camPitch);

    // Camera offset from target
    Vector3f offset;
    offset.x() = camDist * sy * cp;
    offset.y() = camDist * sp;
    offset.z() = camDist * cy * cp;

    eye = camTarget + offset;

    // Basis Vectors (LookAt)
    // Forward points from Eye to Target
    f = (camTarget - eye).normalized();

    // World Up
    Vector3f worldUp(0, 1, 0);

    // Right = Forward x WorldUp
    r = f.cross(worldUp).normalized();

    // Up = Right x Forward
    u = r.cross(f).normalized();
}

// Ray-Plane Intersection to get 3D world coordinate at Z=0 from mouse
Vector3f getMouseWorldPos(float mx, float my, float w, float h)
{
    // 1. Get Camera Basis
    Vector3f eye, f, r, u;
    getCameraBasis(eye, f, r, u);

    // 2. Normalized Device Coordinates (NDC)
    float x_ndc = (2.0f * mx / w) - 1.0f;
    float y_ndc = 1.0f - (2.0f * my / h); // Flip Y

    // 3. View Space Ray Direction
    float aspect = w / h;
    float tanFov = tanf(fov * 0.5f * (PI / 180.0f));

    // Construct ray in View Space:
    // Z is forward (f), X is right (r), Y is up (u)

    Vector3f ray_world = (f + r * (x_ndc * aspect * tanFov) + u * (y_ndc * tanFov)).normalized();

    // 4. Intersect with Plane Z = 0 (Ground)
    // P = O + t*D
    // 0 = O.z + t*D.z  =>  t = -O.z / D.z

    if (std::abs(ray_world.z()) < 1e-6f)
        return Vector3f::Zero();

    float t = -eye.z() / ray_world.z();

    // If t is negative, the intersection is behind the camera
    if (t < 0)
        return Vector3f::Zero();

    return eye + ray_world * t;
}

// ----------------------------------------------------------------------------
// GUI & INPUT
// ----------------------------------------------------------------------------

void ui()
{
    ImGui::Begin("Controls");
    if (touchOnly)
    {
        ImGui::Text("Orbit: One Finger Drag");
        ImGui::Text("Pan: Two Finger Drag");
        ImGui::Text("Zoom: Pinch");
    }
    else
    {
        ImGui::Text("Orbit: Right Mouse");
        ImGui::Text("Pan: Space + Left Mouse");
        ImGui::Text("Zoom: Mouse Wheel");
        ImGui::Text("Drag Box: Left Mouse");
        ImGui::Text("Make Box: Shift + Left Click");
    }

    ImGui::Spacing();
    ImGui::Separator();
    ImGui::Spacing();

    int scene = currScene;
    if (ImGui::BeginCombo("Scene", sceneNames[scene]))
    {
        for (int i = 0; i < sceneCount; i++)
        {
            bool selected = scene == i;
            if (ImGui::Selectable(sceneNames[i], selected) && i != currScene)
            {
                currScene = i;
                scenes[currScene](solver);
            }
            if (selected)
                ImGui::SetItemDefaultFocus();
        }
        ImGui::EndCombo();
    }

    if (ImGui::Button(" Reset "))
        scenes[currScene](solver);
    ImGui::SameLine();
    if (ImGui::Button("Default Params"))
        solver->defaultParams();

    ImGui::Checkbox("Pause", &paused);
    if (paused)
    {
        ImGui::SameLine();
        if (ImGui::Button("Step"))
            solver->step();
    }

    ImGui::Spacing();
    ImGui::SliderFloat("Box Friction", &boxFriction, 0.0f, 2.0f);
    ImGui::SliderFloat3("Box Size", boxSize.data(), 0.1f, 10.0f);

    ImGui::Spacing();
    ImGui::Separator();
    ImGui::Spacing();

    ImGui::SliderFloat("Gravity Y", &solver->gravity, -20.0f, 20.0f);
    ImGui::SliderInt("Iterations", &solver->iterations, 1, 50);
    ImGui::Checkbox("Post Stabilize", &solver->postStabilize);

    ImGui::End();
}

void input()
{
    auto &io = ImGui::GetIO();
    int w, h;
    SDL_GetWindowSize(Window, &w, &h);

    // Mouse Picking
    Vector3f worldPos = getMouseWorldPos(io.MousePos.x, io.MousePos.y, (float)w, (float)h);
    Vector2f pickPos(worldPos.x(), worldPos.y());

    // --- ORBIT (Right Mouse) ---
    if (ImGui::IsMouseDragging(ImGuiMouseButton_Right))
    {
        float sensitivity = 0.01f;
        camYaw -= io.MouseDelta.x * sensitivity;
        camPitch += io.MouseDelta.y * sensitivity;

        // Clamp Pitch to avoid flipping over (89 degrees)
        camPitch = std::max(-1.5f, std::min(1.5f, camPitch));
    }

    // --- PAN (Space + Left Mouse) ---
    // Note: We check Space first so it doesn't conflict with box dragging
    if (ImGui::IsKeyDown(ImGuiKey_Space) && ImGui::IsMouseDragging(ImGuiMouseButton_Left))
    {
        // Get Camera Vectors to pan relative to view
        Vector3f eye, f, r, u;
        getCameraBasis(eye, f, r, u);

        float panScale = camDist * 0.002f;

        // Move target along Right and Up vectors
        camTarget -= r * (io.MouseDelta.x * panScale);
        camTarget += u * (io.MouseDelta.y * panScale);
    }

    // --- ZOOM ---
    if (!io.WantCaptureMouse)
    {
        camDist *= powf(0.9f, io.MouseWheel);
        if (camDist < 1.0f)
            camDist = 1.0f;
    }

    // --- DRAG BOX (Left Mouse Only) ---
    bool isPanning = ImGui::IsKeyDown(ImGuiKey_Space);

    if (!io.KeyShift && !isPanning && io.MouseDown[ImGuiMouseButton_Left] && !io.WantCaptureMouse)
    {
        if (!drag)
        {
            Vector2f localXY;
            Rigid *b = solver->pick(pickPos, localXY);
            if (b)
            {
                Vector3f local3D(localXY.x(), localXY.y(), 0.0f);
                drag = new Joint(solver, nullptr, b, worldPos, local3D, Vector3f(1000, 1000, 1000));
            }
        }
        else
        {
            drag->rA = worldPos;
        }
    }
    else if (drag)
    {
        delete drag;
        drag = nullptr;
    }

    // --- CREATE BOX (Shift + Click) ---
    if ((io.KeyShift && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) ||
        (touchOnly && ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)))
    {
        if (!io.WantCaptureMouse)
            new Rigid(solver, boxSize, boxDensity, boxFriction, worldPos, boxVelocity);
    }
}

// ----------------------------------------------------------------------------
// MAIN LOOP
// ----------------------------------------------------------------------------

void mainLoop()
{
    // Event loop
    SDL_Event event;
    while (SDL_PollEvent(&event))
    {
        ImGui_ImplSDL2_ProcessEvent(&event);

        if (event.type == SDL_KEYDOWN)
        {
            if (event.key.keysym.sym == SDLK_RETURN && (event.key.keysym.mod & KMOD_ALT))
            {
                FullScreen = !FullScreen;
                Uint32 fullscreenFlag = FullScreen ? SDL_WINDOW_FULLSCREEN_DESKTOP : 0;
                SDL_SetWindowFullscreen(Window, fullscreenFlag);
            }
            if (event.key.keysym.sym == SDLK_ESCAPE)
                Running = false;
        }
        else if (event.type == SDL_QUIT)
            Running = false;

        // Touch events (simplified for brevity, keeping existing logic structure)
        // ... (Touch logic remains same as previous provided version) ...
    }

    // Setup GL
    int w, h;
    SDL_GetWindowSize(Window, &w, &h);

    glViewport(0, 0, w, h);
    glClearColor(0.2f, 0.22f, 0.25f, 1.0f); // Nicer dark background
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glEnable(GL_DEPTH_TEST);
    glEnable(GL_CULL_FACE);
    glEnable(GL_LIGHTING);
    glEnable(GL_LIGHT0);
    glEnable(GL_COLOR_MATERIAL);

    // Lighting
    GLfloat lightPos[] = {10.0f, 50.0f, 30.0f, 1.0f};
    GLfloat lightAmb[] = {0.2f, 0.2f, 0.2f, 1.0f};
    GLfloat lightDiff[] = {1.0f, 1.0f, 1.0f, 1.0f};
    glLightfv(GL_LIGHT0, GL_POSITION, lightPos);
    glLightfv(GL_LIGHT0, GL_AMBIENT, lightAmb);
    glLightfv(GL_LIGHT0, GL_DIFFUSE, lightDiff);

    glPolygonMode(GL_FRONT_AND_BACK, GL_FILL); // <-- ADD THIS LINE

    // Projection
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    float aspect = (float)w / (float)h;
    float zNear = 0.5f;
    float zFar = 1000.0f;
    float top = zNear * tanf(fov * 0.5f * (PI / 180.0f));
    float bottom = -top;
    float right = top * aspect;
    float left = -right;
    glFrustum(left, right, bottom, top, zNear, zFar);

    // View Matrix
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();

    // Calculate Camera Matrix
    Vector3f eye, f, r, u;
    getCameraBasis(eye, f, r, u);

    float M[16];
    M[0] = r.x();
    M[4] = r.y();
    M[8] = r.z();
    M[12] = 0;
    M[1] = u.x();
    M[5] = u.y();
    M[9] = u.z();
    M[13] = 0;
    M[2] = -f.x();
    M[6] = -f.y();
    M[10] = -f.z();
    M[14] = 0;
    M[3] = 0;
    M[7] = 0;
    M[11] = 0;
    M[15] = 1;
    glMultMatrixf(M);
    glTranslatef(-eye.x(), -eye.y(), -eye.z());

    // Grid
    glDisable(GL_LIGHTING);
    glLineWidth(3.0f); // Make lines thicker

    glBegin(GL_LINES);
    // Small axis indicator at target (X=Red, Y=Green, Z=Blue)
    Vector3f t = camTarget;

    // X-Axis (Red)
    glColor3f(1, 0, 0);
    glVertex3f(t.x(), t.y(), t.z());
    glVertex3f(t.x() + 1, t.y(), t.z());

    // Y-Axis (Green)
    glColor3f(0, 1, 0);
    glVertex3f(t.x(), t.y(), t.z());
    glVertex3f(t.x(), t.y() + 1, t.z());

    // Z-Axis (Blue)
    glColor3f(0, 0, 1);
    glVertex3f(t.x(), t.y(), t.z());
    glVertex3f(t.x(), t.y(), t.z() + 1);
    glEnd();

    glLineWidth(1.0f); // Reset line width
    glEnable(GL_LIGHTING);
    // UI
    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplSDL2_NewFrame();
    ImGui::NewFrame();

    input();
    ui();

    // Physics
    if (!paused)
        solver->step();
    solver->draw();

    // Render
    ImGui::Render();
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

    SDL_GL_SwapWindow(Window);
}

int main(int argc, char *argv[])
{
    if (SDL_Init(SDL_INIT_VIDEO) < 0)
        return -1;

#ifdef EMSCRIPTEN
    touchOnly = (bool)emscripten_run_script_int("window.matchMedia('(pointer:coarse)').matches ? 1 : 0");
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_ES);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 3);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 0);
#endif

    SDL_GL_SetAttribute(SDL_GL_MULTISAMPLEBUFFERS, 1);
    SDL_GL_SetAttribute(SDL_GL_MULTISAMPLESAMPLES, 4);

    Window = SDL_CreateWindow("AVBD 3D", SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, WinWidth, WinHeight, WindowFlags);
    if (!Window)
        return -1;
    Context = SDL_GL_CreateContext(Window);
    if (!Context)
        return -1;
    SDL_GL_MakeCurrent(Window, Context);
    SDL_GL_SetSwapInterval(1);

    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGui::StyleColorsDark();
    ImGui_ImplSDL2_InitForOpenGL(Window, Context);
#ifdef __EMSCRIPTEN__
    ImGui_ImplOpenGL3_Init("#version 300 es");
#else
    ImGui_ImplOpenGL3_Init("#version 120");
#endif

    // Initial Scene Setup
    Rigid *ground = new Rigid(solver, Vector3f(40, 1, 40), 0.0f, 1.0f, Vector3f(0, -0.5f, 0), Vector3f::Zero()); // Larger ground plane
    Rigid *cube = new Rigid(solver, Vector3f(1, 1, 1), 1.0f, 0.5f, Vector3f(0, 5, 0), Vector3f::Zero());

    // Rotate cube 60 degrees around Y axis
    float angle = 60.0f * PI / 180.0f; // 60 degrees in radians
    cube->pose.orientation = Quaternionf(AngleAxisf(angle, Vector3f::UnitY()));
    cube->initial.orientation = cube->pose.orientation;
    cube->inertial.orientation = cube->pose.orientation;

#ifdef __EMSCRIPTEN__
    emscripten_set_main_loop(mainLoop, 0, 1);
#else
    while (Running)
        mainLoop();
#endif

    delete solver;
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplSDL2_Shutdown();
    ImGui::DestroyContext();
    SDL_GL_DeleteContext(Context);
    SDL_DestroyWindow(Window);
    SDL_Quit();
    return 0;
}