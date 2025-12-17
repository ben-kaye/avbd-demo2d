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

#pragma once

#include "solver.h"
#include <cmath>

using namespace Eigen;

// Helper to create a rotation quaternion around Z axis
static Quaternionf rotZ(float angle) {
    return Quaternionf(AngleAxisf(angle, Vector3f::UnitZ()));
}

// Helper to create a rigid body with explicit rotation
static Rigid* createBody(Solver* solver, Vector3f size, float density, float friction, Vector3f pos, Quaternionf rot) {
    Rigid* b = new Rigid(solver, size, density, friction, pos);
    b->pose.orientation = rot;
    b->initial.orientation = rot;
    b->inertial.orientation = rot;
    return b;
}

static void sceneEmpty(Solver *solver)
{
    solver->clear();
}

static void sceneGround(Solver *solver)
{
    solver->clear();
    // Ground with some thickness
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0, -0.5f, 0});
}

static void sceneBoxDrop(Solver *solver)
{
    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0, -0.5f, 0});
    new Rigid(solver, {1, 1, 1}, 1.0f, 0.5f, {0, 10, 0});
}

static void sceneDynamicFriction(Solver *solver)
{
    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0, -0.5f, 0});
    for (int x = 0; x <= 10; x++)
        new Rigid(solver, {1, 0.5f, 1}, 1.0f, 5.0f - (x / 10.0f * 5.0f), {-30.0f + x * 2.0f, 0.75f, 0}, {10.0f, 0, 0});
}

static void sceneStaticFriction(Solver *solver)
{
    solver->clear();
    // Ramp
    Quaternionf rampRot = rotZ(3.14159f / 6.0f);
    Rigid* ramp = new Rigid(solver, {100, 1, 10}, 0.0f, 1.0f, {0, 0, 0});
    ramp->pose.orientation = rampRot;
    ramp->initial.orientation = rampRot;
    ramp->inertial.orientation = rampRot;

    for (int y = 0; y <= 10; y++) {
        Vector3f pos = {0.0f, y * 1.0f + 5.0f, 0.0f}; // Adjust height slightly for 30 deg slope
        // Actually we want them placed ON the slope.
        // For simplicity in this demo, just drop them above.
        Rigid* b = new Rigid(solver, {5, 0.5f, 1}, 1.0f, 1.0f, pos);
        b->pose.orientation = rampRot;
    }
}

static void scenePyramid(Solver *solver)
{
    const int SIZE = 20;
    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0.0f, -0.5f, 0.0f});
    
    float boxW = 1.0f;
    float boxH = 0.5f;
    
    for (int y = 0; y < SIZE; y++)
        for (int x = 0; x < SIZE - y; x++)
            new Rigid(solver, {boxW, boxH, 1}, 1.0f, 0.5f, {x * (boxW+0.1f) + y * 0.5f - SIZE / 2.0f, y * (boxH + 0.01f) + 0.5f, 0.0f});
}

static void sceneRope(Solver *solver)
{
    solver->clear();
    Rigid *prev = 0;
    for (int i = 0; i < 20; i++)
    {
        // Static anchor for first link
        float mass = (i == 0) ? 0.0f : 1.0f;
        Rigid *curr = new Rigid(solver, {1, 0.5f, 0.5f}, mass, 0.5f, {(float)i, 10.0f, 0.0f});
        if (prev)
            new Joint(solver, prev, curr, {0.5f, 0, 0}, {-0.5f, 0, 0}, {INFINITY, INFINITY, INFINITY});
        prev = curr;
    }
}

static void sceneHeavyRope(Solver *solver)
{
    const int N = 20;
    const float SIZE = 30;
    solver->clear();
    Rigid *prev = 0;
    for (int i = 0; i < N; i++)
    {
        Vector3f dims = (i == N - 1) ? Vector3f(SIZE, SIZE, 1) : Vector3f(1, 0.5f, 0.5f);
        float mass = (i == 0) ? 0.0f : 1.0f;
        
        Rigid *curr = new Rigid(solver, dims, mass, 0.5f, {(float)i + (i == N - 1 ? SIZE / 2 : 0), 10.0f, 0.0f});
        
        Vector3f anchorA = {0.5f, 0, 0};
        Vector3f anchorB = (i == N - 1) ? Vector3f(-SIZE / 2, 0, 0) : Vector3f(-0.5f, 0, 0);
        
        if (prev)
            new Joint(solver, prev, curr, anchorA, anchorB, {INFINITY, INFINITY, INFINITY});
        prev = curr;
    }
}

static void sceneHangingRope(Solver *solver)
{
    const int N = 50;
    const float SIZE = 10;
    solver->clear();
    Rigid *prev = 0;
    for (int i = 0; i < N; i++)
    {
        Vector3f dims = (i == N - 1) ? Vector3f(SIZE, SIZE, 1) : Vector3f(0.5f, 1.0f, 0.5f);
        float mass = (i == 0) ? 0.0f : 1.0f;
        
        Rigid *curr = new Rigid(solver, dims, mass, 0.5f, {0.0f, 10.0f - ((float)i + (i == N - 1 ? SIZE / 2 : 0)), 0.0f});
        
        Vector3f anchorA = {0, -0.5f, 0};
        Vector3f anchorB = (i == N - 1) ? Vector3f(0, SIZE / 2, 0) : Vector3f(0, 0.5f, 0);

        if (prev)
            new Joint(solver, prev, curr, anchorA, anchorB, {INFINITY, INFINITY, INFINITY});
        prev = curr;
    }
}

static void sceneSpring(Solver *solver)
{
    solver->clear();
    Rigid *anchor = new Rigid(solver, {1, 1, 1}, 0.0f, 0.5f, {0.0f, 10.0f, 0.0f});
    Rigid *block = new Rigid(solver, {4, 4, 4}, 1.0f, 0.5f, {0.0f, -8.0f, 0.0f});
    new Spring(solver, anchor, block, {0, 0, 0}, {0, 0, 0}, 100.0f, 10.0f);
}

static void sceneSpringsRatio(Solver *solver)
{
    const int N = 8;
    solver->clear();
    Rigid *prev = 0;
    for (int i = 0; i < N; i++)
    {
        float mass = (i == 0 || i == N - 1) ? 0.0f : 1.0f;
        Rigid *curr = new Rigid(solver, {1, 0.5f, 1}, mass, 0.5f, {(float)i * 4, 10.0f, 0.0f});
        if (prev)
            new Spring(solver, prev, curr, {0.5f, 0, 0}, {-0.5f, 0, 0}, i % 2 == 0 ? 1000.0f : 1000000.0f, 0.1f);
        prev = curr;
    }
}

static void sceneStack(Solver *solver)
{
    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0, -0.5f, 0});
    for (int i = 0; i < 20; i++)
        new Rigid(solver, {1, 1, 1}, 1.0f, 0.5f, {0, i * 1.1f + 0.5f, 0});
}

static void sceneStackRatio(Solver *solver)
{
    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0, -0.5f, 0});
    for (int i = 0, y = 1, s = 1; i < 6; i++)
    {
        new Rigid(solver, {(float)s, (float)s, (float)s}, 1.0f, 0.5f, {0, (float)y, 0});
        y += s * 3 / 2; // Rough stacking height
        s *= 2;
    }
}

static void sceneRod(Solver *solver)
{
    solver->clear();
    Rigid *prev = 0;
    for (int i = 0; i < 20; i++)
    {
        float mass = (i == 0) ? 0.0f : 1.0f;
        Rigid *curr = new Rigid(solver, {1, 0.5f, 0.5f}, mass, 0.5f, {(float)i, 10.0f, 0.0f});
        if (prev)
            new Joint(solver, prev, curr, {0.5f, 0, 0}, {-0.5f, 0, 0}, {INFINITY, INFINITY, INFINITY});
        prev = curr;
    }
}

static void sceneSoftBody(Solver *solver)
{
    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0.0f, -0.5f, 0.0f});

    const float Klin = 1000.0f;
    // const float Kang = 100.0f; // Angular spring not implemented in Spring class yet
    const int W = 15, H = 5;
    const int N = 2; // Bodies
    
    // Grid of bodies connected by joints (Cloth-like)
    for (int i = 0; i < N; i++)
    {
        Rigid *grid[W][H];
        for (int x = 0; x < W; x++)
            for (int y = 0; y < H; y++)
                grid[x][y] = new Rigid(solver, {0.8f, 0.8f, 0.8f}, 1.0f, 0.5f, {(float)x, (float)y + H * i * 2.0f + 5.0f, 0.0f});

        for (int x = 1; x < W; x++)
            for (int y = 0; y < H; y++)
                new Joint(solver, grid[x - 1][y], grid[x][y], {0.4f, 0, 0}, {-0.4f, 0, 0}, {Klin, Klin, Klin});

        for (int x = 0; x < W; x++)
            for (int y = 1; y < H; y++)
                new Joint(solver, grid[x][y - 1], grid[x][y], {0, 0.4f, 0}, {0, -0.4f, 0}, {Klin, Klin, Klin});

        // Add IgnoreCollision to prevent internal grid collisions if desired
        for (int x = 1; x < W; x++)
        {
            for (int y = 1; y < H; y++)
            {
                new IgnoreCollision(solver, grid[x - 1][y - 1], grid[x][y]);
                new IgnoreCollision(solver, grid[x][y - 1], grid[x - 1][y]);
            }
        }
    }
}

static void sceneJointGrid(Solver *solver)
{
    solver->clear();

    const int W = 15, H = 15; // Reduced from 25 for performance in debug

    Rigid *grid[W][H];
    for (int x = 0; x < W; x++)
        for (int y = 0; y < H; y++)
        {
            float mass = (y == H - 1 && (x == 0 || x == W - 1)) ? 0.0f : 1.0f; // Pin corners
            grid[x][y] = new Rigid(solver, {1, 1, 0.2f}, mass, 0.5f, {(float)x, (float)y, 0.0f});
        }

    for (int x = 1; x < W; x++)
        for (int y = 0; y < H; y++)
            new Joint(solver, grid[x - 1][y], grid[x][y], {0.5f, 0, 0}, {-0.5f, 0, 0});

    for (int x = 0; x < W; x++)
        for (int y = 1; y < H; y++)
            new Joint(solver, grid[x][y - 1], grid[x][y], {0, 0.5f, 0}, {0, -0.5f, 0});

    for (int x = 1; x < W; x++)
    {
        for (int y = 1; y < H; y++)
        {
            new IgnoreCollision(solver, grid[x - 1][y - 1], grid[x][y]);
            new IgnoreCollision(solver, grid[x][y - 1], grid[x - 1][y]);
        }
    }
}

static void sceneNet(Solver *solver)
{
    const int N = 40;

    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0.0f, -0.5f, 0.0f});

    Rigid *prev = 0;
    for (int i = 0; i < N; i++)
    {
        float mass = (i == 0 || i == N - 1) ? 0.0f : 1.0f;
        Rigid *curr = new Rigid(solver, {1, 0.5f, 0.5f}, mass, 0.5f, {(float)i - N / 2.0f, 10.0f, 0.0f});
        if (prev)
            new Joint(solver, prev, curr, {0.5f, 0, 0}, {-0.5f, 0, 0}, {INFINITY, INFINITY, 0.0f});
        prev = curr;
    }

    // Boxes falling onto the net
    for (int x = 0; x < N / 4; x++)
        for (int y = 0; y < N / 8; y++)
            new Rigid(solver, {1, 1, 1}, 1.0f, 0.5f, {(float)x - N / 8.0f, (float)y + 15.0f, 0.0f});
}

static void sceneMotor(Solver *solver)
{
    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0.0f, -10.0f, 0.0f});

    Rigid *a0 = new Rigid(solver, {5, 0.5f, 1.0f}, 1.0f, 0.5f, {0.0f, 0.0f, 0.0f});
    new Joint(solver, 0, a0, {0, 0, 0}, {0, 0, 0}, {INFINITY, INFINITY, 0.0f});
    new Motor(solver, 0, a0, 5.0f, 5000.0f); // Slower speed, higher torque for visibility
}

static void sceneFracture(Solver *solver)
{
    const int N = 10;
    const int M = 15;

    solver->clear();
    new Rigid(solver, {100, 1, 100}, 0.0f, 0.5f, {0.0f, -0.5f, 0.0f});

    // Bridge
    Rigid *prev = 0;
    for (int i = 0; i <= N; i++)
    {
        float mass = 1.0f; // Floating bridge? Or pinned? Let's make ends pinned if we want a static bridge.
        // Original code pinned ends by attaching to world? No, it used Joint(prev, curr).
        // Let's pin the first one.
        if (i == 0) mass = 0.0f; 
        
        Rigid *curr = new Rigid(solver, {1, 0.5f, 2}, mass, 0.5f, {(float)i - N / 2.0f, 6.0f, 0.0f});
        if (prev)
            new Joint(solver, prev, curr, {0.5f, 0, 0}, {-0.5f, 0, 0}, {INFINITY, INFINITY, INFINITY}, 500.0f);
        prev = curr;
    }

    // Supports
    new Rigid(solver, {1, 5, 2}, 0.0f, 0.5f, {-N / 2.0f, 2.5f, 0});
    new Rigid(solver, {1, 5, 2}, 0.0f, 0.5f, {N / 2.0f, 2.5f, 0});

    // Load
    for (int i = 0; i < M; i++)
        new Rigid(solver, {2, 1, 1}, 1.0f, 0.5f, {0, i * 2.0f + 8.0f, 0});
}

static void sceneCards(Solver *solver)
{
    solver->clear();
    new Rigid(solver, {80.0f, 1.0f, 80.0f}, 0.0f, 0.7f, {0.0f, -2.0f, 0.0f});

    float cardHeight = 0.2f * 4.0f; // Taller for visibility
    float cardThickness = 0.02f * 4.0f;
    float cardWidth = 0.15f * 4.0f; // Z-dimension

    Quaternionf angle0 = rotZ(25.0f * 3.14159f / 180.0f);
    Quaternionf angle1 = rotZ(-25.0f * 3.14159f / 180.0f);
    Quaternionf angle2 = rotZ(0.5f * 3.14159f);

    int Nb = 5;
    float z0 = 0.0f; // X-axis in 2D logic
    float y = cardHeight * 0.5f - 0.5f; // Adjust starting height
    
    // Convert 2D logic X/Y to 3D X/Y
    while (Nb)
    {
        float x = z0;
        for (int i = 0; i < Nb; i++)
        {
            if (i != Nb - 1)
            {
                // Top flat card
                createBody(solver, {cardThickness, cardHeight, cardWidth}, 1.0f, 0.7f, {x + 0.35f, y + cardHeight * 0.5f, 0.0f}, angle2);
            }

            // Left leaning card
            createBody(solver, {cardThickness, cardHeight, cardWidth}, 1.0f, 0.7f, {x, y, 0.0f}, angle1);

            x += 0.35f;

            // Right leaning card
            createBody(solver, {cardThickness, cardHeight, cardWidth}, 1.0f, 0.7f, {x, y, 0.0f}, angle0);

            x += 0.35f;
        }
        y += cardHeight - 0.05f;
        z0 += 0.35f;
        Nb--;
    }
}

static void (*scenes[])(Solver *) =
    {
        sceneEmpty,
        sceneGround,
        sceneDynamicFriction,
        sceneStaticFriction,
        scenePyramid,
        sceneCards,
        sceneRope,
        sceneHeavyRope,
        sceneHangingRope,
        sceneSpring,
        sceneSpringsRatio,
        sceneStack,
        sceneStackRatio,
        sceneRod,
        sceneSoftBody,
        sceneJointGrid,
        sceneNet,
        sceneMotor,
        sceneFracture};

static const char *sceneNames[] = {
    "Empty",
    "Ground",
    "Dynamic Friction",
    "Static Friction",
    "Pyramid",
    "Cards",
    "Rope",
    "Heavy Rope",
    "Hanging Rope",
    "Spring",
    "Spring Ratio",
    "Stack",
    "Stack Ratio",
    "Rod",
    "Soft Body",
    "Joint Grid",
    "Net",
    "Motor",
    "Fracture"};

static const int sceneCount = 19;