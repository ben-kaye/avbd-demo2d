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
// #include "scenes.h" // Commented out until you port your scenes to the new API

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

// Camera State
float camDist = 30.0f;                  // Distance from origin (Z-axis)
Vector3f camTarget = Vector3f(0, 5, 0); // Where the camera looks
float fov = 45.0f;

int currScene = 4;
Vector3f boxSize = Vector3f(1.0f, 1.0f, 1.0f);
Vector3f boxVelocity = Vector3f(0, 0, 0);
float boxFriction = 0.5f;
float boxDensity = 1.0f;
bool paused = false;

bool touchOnly = false;
std::map<SDL_FingerID, Vector2f> activeFingers;
Vector2f prevGestureCenter;
bool hasPrevGestureCenter = false;

// Helper: Ray-Plane Intersection to get 3D world coordinate at Z=0 from mouse
Vector3f getMouseWorldPos(float mx, float my, float w, float h)
{
    // 1. Normalized Device Coordinates (NDC)
    float x_ndc = (2.0f * mx / w) - 1.0f;
    float y_ndc = 1.0f - (2.0f * my / h); // Flip Y

    // 2. View Space Ray
    float aspect = w / h;
    float tanFov = tanf(fov * 0.5f * (PI / 180.0f));

    Vector3f ray_view(x_ndc * aspect * tanFov, y_ndc * tanFov, -1.0f);

    // 3. World Space Ray (Camera is at camTarget + (0,0,camDist))
    // We assume camera looks down -Z, so View->World rotation is identity
    Vector3f ray_world = ray_view.normalized();
    Vector3f camPos = camTarget + Vector3f(0, 0, camDist);

    // 4. Intersect with Plane Z = 0
    // P = O + t*D
    // 0 = O.z + t*D.z  =>  t = -O.z / D.z
    if (std::abs(ray_world.z()) < 1e-6f)
        return Vector3f::Zero(); // Parallel

    float t = -camPos.z() / ray_world.z();
    return camPos + ray_world * t;
}

void ui()
{
    // Draw the ImGui UI
    ImGui::Begin("Controls");
    if (touchOnly)
    {
        ImGui::Text("Move Cam: Two-Finger Drag");
        ImGui::Text("Zoom Cam: Pinch");
        ImGui::Text("Make Box: Double Tap");
        ImGui::Text("Drag Box: Tap and Hold");
    }
    else
    {
        ImGui::Text("Move Cam: Right Mouse Drag");
        ImGui::Text("Zoom Cam: Mouse Wheel");
        ImGui::Text("Make Box: Shift + Left Click");
        ImGui::Text("Drag Box: Left Click");
    }

    ImGui::Spacing();
    ImGui::Separator();
    ImGui::Spacing();

    /* // Scene selection logic (Disabled until scenes.h is ported)
    int scene = currScene;
    if (ImGui::BeginCombo("Scene", "Scenes (Disabled)"))
    {
        // ... scene loop ...
        ImGui::EndCombo();
    }
    */

    if (ImGui::Button(" Clear World "))
        solver->clear();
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
    ImGui::SliderFloat3("Box Velocity", boxVelocity.data(), -20.0f, 20.0f);

    ImGui::Spacing();
    ImGui::Separator();
    ImGui::Spacing();

    ImGui::SliderFloat("Gravity Y", &solver->gravity, -20.0f, 20.0f);
    ImGui::SliderFloat("Dt", &solver->dt, 0.001f, 0.1f);
    ImGui::SliderInt("Iterations", &solver->iterations, 1, 50);

    if (!solver->postStabilize)
        ImGui::SliderFloat("Alpha", &solver->alpha, 0.0f, 1.0f);
    ImGui::SliderFloat("Beta", &solver->beta, 0.0f, 1000000.0f, "%.f", ImGuiSliderFlags_Logarithmic);
    ImGui::SliderFloat("Gamma", &solver->gamma, 0.0f, 1.0f);

    ImGui::Checkbox("Post Stabilize", &solver->postStabilize);

    ImGui::End();
}

void input()
{
    auto &io = ImGui::GetIO();
    int w, h;
    SDL_GetWindowSize(Window, &w, &h);

    // Convert mouse to world position on Z=0 plane
    Vector3f worldPos = getMouseWorldPos(io.MousePos.x, io.MousePos.y, (float)w, (float)h);

    // Convert to Vector2f for the Solver::pick API
    Vector2f pickPos(worldPos.x(), worldPos.y());

    // Camera Controls (Right Mouse to Pan)
    if (ImGui::IsMouseDragging(ImGuiMouseButton_Right))
    {
        // Simple 1:1 scaling guess, could be improved with depth math
        float panScale = camDist * 0.002f;
        camTarget.x() -= io.MouseDelta.x * panScale;
        camTarget.y() += io.MouseDelta.y * panScale;
    }

    // Zoom
    camDist *= powf(0.9f, io.MouseWheel);
    if (camDist < 1.0f)
        camDist = 1.0f;

    // Drag box (Left Mouse)
    if (!io.KeyShift && io.MouseDown[ImGuiMouseButton_Left])
    {
        if (!drag)
        {
            Vector2f localXY;
            Rigid *b = solver->pick(pickPos, localXY);
            if (b)
            {
                // Create a joint to drag the body
                // local anchor needs to be 3D. Solver::pick gives us XY local.
                Vector3f local3D(localXY.x(), localXY.y(), 0.0f);

                // Joint connects World Point (cursor) to Body Point (local)
                // We use high stiffness for dragging
                drag = new Joint(solver, nullptr, b, worldPos, local3D, Vector3f(1000, 1000, 1000));
            }
        }
        else
        {
            // Update the target point of the drag joint (rA is World Anchor)
            drag->rA = worldPos;
        }
    }
    else if (drag)
    {
        delete drag;
        drag = nullptr;
    }

    // Create box (Shift + Click or Double Tap)
    if ((io.KeyShift && ImGui::IsMouseClicked(ImGuiMouseButton_Left)) ||
        (touchOnly && ImGui::IsMouseDoubleClicked(ImGuiMouseButton_Left)))
    {
        // Check if we didn't click on UI
        if (!io.WantCaptureMouse)
        {
            new Rigid(solver, boxSize, boxDensity, boxFriction, worldPos, boxVelocity);
        }
    }
}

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
        {
            Running = false;
        }
        else if (event.type == SDL_FINGERDOWN)
        {
            int w, h;
            SDL_GetWindowSize(Window, &w, &h);
            activeFingers[event.tfinger.fingerId] = Vector2f(event.tfinger.x * w, event.tfinger.y * h);
            if (activeFingers.size() != 2)
                hasPrevGestureCenter = false;
        }
        else if (event.type == SDL_FINGERUP)
        {
            activeFingers.erase(event.tfinger.fingerId);
            hasPrevGestureCenter = false;
        }
        else if (event.type == SDL_MULTIGESTURE)
        {
            if (event.mgesture.numFingers == 2)
            {
                int w, h;
                SDL_GetWindowSize(Window, &w, &h);
                Vector2f center(event.mgesture.x * w, event.mgesture.y * h);

                // Pan
                if (hasPrevGestureCenter)
                {
                    Vector2f delta = center - prevGestureCenter;
                    float panScale = camDist * 0.002f;
                    camTarget.x() -= delta.x() * panScale;
                    camTarget.y() += delta.y() * panScale; // Screen Y is inverted relative to world Y
                }
                prevGestureCenter = center;
                hasPrevGestureCenter = true;

                // Zoom
                float dDist = event.mgesture.dDist;
                if (dDist != 0.0f)
                {
                    camDist /= (1.0f + dDist * 2.0f);
                }
            }
        }
    }

    // Setup GL
    int w, h;
    SDL_GetWindowSize(Window, &w, &h);

    glViewport(0, 0, w, h);
    glClearColor(0.9f, 0.9f, 0.95f, 1.0f); // Slight blue tint for 3D feel
    glClear(GL_COLOR_BUFFER_BIT | GL_DEPTH_BUFFER_BIT);

    glEnable(GL_DEPTH_TEST);
    glEnable(GL_CULL_FACE);
    glEnable(GL_LIGHTING);
    glEnable(GL_LIGHT0);
    glEnable(GL_COLOR_MATERIAL);

    // Lighting Setup
    GLfloat lightPos[] = {10.0f, 20.0f, 30.0f, 1.0f};
    GLfloat lightAmb[] = {0.2f, 0.2f, 0.2f, 1.0f};
    GLfloat lightDiff[] = {1.0f, 1.0f, 1.0f, 1.0f};
    glLightfv(GL_LIGHT0, GL_POSITION, lightPos);
    glLightfv(GL_LIGHT0, GL_AMBIENT, lightAmb);
    glLightfv(GL_LIGHT0, GL_DIFFUSE, lightDiff);

    // Projection Matrix (Perspective)
    glMatrixMode(GL_PROJECTION);
    glLoadIdentity();
    float aspect = (float)w / (float)h;
    float zNear = 0.1f;
    float zFar = 1000.0f;
    float top = zNear * tanf(fov * 0.5f * (PI / 180.0f));
    float bottom = -top;
    float right = top * aspect;
    float left = -right;
    glFrustum(left, right, bottom, top, zNear, zFar);

    // View Matrix (Camera)
    glMatrixMode(GL_MODELVIEW);
    glLoadIdentity();

    // LookAt (Eye, Target, Up)
    // Eye = Target + (0, 0, Dist)
    Vector3f eye = camTarget + Vector3f(0, 0, camDist);
    Vector3f up(0, 1, 0);

    // Manual LookAt matrix construction for pure OpenGL 1.x
    Vector3f f = (camTarget - eye).normalized();
    Vector3f s = f.cross(up).normalized();
    Vector3f u = s.cross(f);

    float M[16];
    M[0] = s.x();
    M[4] = s.y();
    M[8] = s.z();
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

    // Draw Ground Grid (Visual aid)
    glDisable(GL_LIGHTING);
    glBegin(GL_LINES);
    glColor3f(0.8f, 0.8f, 0.8f);
    for (int i = -20; i <= 20; i++)
    {
        glVertex3f((float)i, -20.0f, 0);
        glVertex3f((float)i, 20.0f, 0);
        glVertex3f(-20.0f, (float)i, 0);
        glVertex3f(20.0f, (float)i, 0);
    }
    glEnd();
    glEnable(GL_LIGHTING);

    // UI Logic
    ImGui_ImplOpenGL3_NewFrame();
    ImGui_ImplSDL2_NewFrame();
    ImGui::NewFrame();

    input();
    ui();

    // Step solver and draw it
    if (!paused)
        solver->step();
    solver->draw();

    // ImGUI rendering
    ImGui::Render();
    ImGui_ImplOpenGL3_RenderDrawData(ImGui::GetDrawData());

    SDL_GL_SwapWindow(Window);
}

int main(int argc, char *argv[])
{
    // Initialize SDL
    if (SDL_Init(SDL_INIT_VIDEO) < 0)
    {
        printf("Failed to initialize SDL: %s\n", SDL_GetError());
        return -1;
    }

#ifdef EMSCRIPTEN
    touchOnly = (bool)emscripten_run_script_int("window.matchMedia('(pointer:coarse)').matches ? 1 : 0");
#endif

    SDL_GL_SetAttribute(SDL_GL_MULTISAMPLEBUFFERS, 1);
    SDL_GL_SetAttribute(SDL_GL_MULTISAMPLESAMPLES, 4);

#ifdef EMSCRIPTEN
    // WebGL setup
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_PROFILE_MASK, SDL_GL_CONTEXT_PROFILE_ES);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MAJOR_VERSION, 3);
    SDL_GL_SetAttribute(SDL_GL_CONTEXT_MINOR_VERSION, 0);
#endif

    // Create the SDL window
    Window = SDL_CreateWindow("AVBD 3D", SDL_WINDOWPOS_CENTERED, SDL_WINDOWPOS_CENTERED, WinWidth, WinHeight, WindowFlags);
    if (!Window)
        return -1;

    Context = SDL_GL_CreateContext(Window);
    if (!Context)
        return -1;

    SDL_GL_MakeCurrent(Window, Context);
    SDL_GL_SetSwapInterval(1);

    // Setup Dear ImGui
    IMGUI_CHECKVERSION();
    ImGui::CreateContext();
    ImGuiIO &io = ImGui::GetIO();
    (void)io;

#ifdef EMSCRIPTEN
    const float uiScale = touchOnly ? 2.0f : 1.0f;
#else
    const float uiScale = 1.0f;
#endif

    ImFontConfig font_config;
    font_config.SizePixels = 13.0f * uiScale;
    io.Fonts->AddFontDefault(&font_config);

    ImGui::StyleColorsDark();
    ImGui::GetStyle().ScaleAllSizes(uiScale);

    ImGui_ImplSDL2_InitForOpenGL(Window, Context);
#ifdef __EMSCRIPTEN__
    ImGui_ImplOpenGL3_Init("#version 300 es");
#else
    ImGui_ImplOpenGL3_Init("#version 120"); // Using 120 for compatibility with fixed-pipeline
#endif

    // Setup a default scene (since scenes.h is disabled)
    // Create a ground (static) and a falling box
    new Rigid(solver, Vector3f(10, 1, 10), 0.0f, 1.0f, Vector3f(0, -5, 0)); // Static Floor
    new Rigid(solver, Vector3f(1, 1, 1), 1.0f, 0.5f, Vector3f(0, 5, 0));    // Falling Box

#ifdef __EMSCRIPTEN__
    emscripten_set_main_loop(mainLoop, 0, 1);
#else
    while (Running)
    {
        mainLoop();
    }
#endif

    // Cleanup
    delete solver;
    ImGui_ImplOpenGL3_Shutdown();
    ImGui_ImplSDL2_Shutdown();
    ImGui::DestroyContext();
    SDL_GL_DeleteContext(Context);
    SDL_DestroyWindow(Window);
    SDL_Quit();

    return 0;
}