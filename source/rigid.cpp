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

#include "solver.h"
#include "renderer.h"
#include <iostream>

// ----------------------------------------------------------------------------
// RIGID BODY (BASE) IMPLEMENTATION
// ----------------------------------------------------------------------------

Rigid::Rigid(Solver *solver, float density, float friction, Vector3f position, Vector3f linearVel)
    : solver(solver), forces(nullptr), next(nullptr), friction(friction)
{
    // 1. Initialize Poses (Current, Initial, Inertial)
    pose = Pose(position, Quaternionf::Identity());
    initial = pose;
    inertial = pose;

    // 2. Initialize Velocity (Spatial: 6x1)
    velocity.setZero();
    velocity.head<3>() = linearVel;
    prevVelocity = velocity;

    // 3. Add to Solver's Linked List
    next = solver->bodies;
    solver->bodies = this;

    // 4. Default Mass/Inertia (Subclasses must override these if non-zero)
    mass = 0.0f;
    invMass = 0.0f;
    inertiaTensor.setZero();
    invInertiaTensor.setZero();
    invInertiaWorld.setZero();
    radius = 0.0f;
}
Rigid::~Rigid()
{
    // Remove from linked list
    Rigid **p = &solver->bodies;

    // Safety check to avoid crashing if list is empty or body not found
    while (*p && *p != this)
        p = &(*p)->next;

    if (*p)
        *p = next;
}

bool Rigid::constrainedTo(Rigid *other) const
{
    // Check if this body is constrained to the other body via any force type
    for (Force *f = forces; f != nullptr; f = f->next)
    {
        if ((f->bodyA == this && f->bodyB == other) || (f->bodyA == other && f->bodyB == this))
            return true;
    }
    return false;
}

void Rigid::updateInertia()
{
    // Transform local inertia tensor to world space
    // I_world = R * I_local * R^T
    Matrix3f R = pose.orientation.toRotationMatrix();
    intertiaWorld = R * inertiaTensor * R.transpose();
    invInertiaWorld = R * invInertiaTensor * R.transpose();
}

void Rigid::draw()
{
    if (meshVertices.empty())
        return;

    Matrix3f R = pose.orientation.toRotationMatrix();
    Vector3f p = pose.position;

    // ------------------------------------------------------------------
    // Generic Convex Hull Drawing with Modern Renderer
    // ------------------------------------------------------------------

    // 1. Build mesh vertices for solid faces (triangulated)
    std::vector<MeshVertex> meshVerts;
    meshVerts.reserve(meshFaces.size() * 6); // Estimate for quads -> 2 triangles each

    for (const auto &faceIndices : meshFaces)
    {
        if (faceIndices.size() < 3)
            continue;

        // Calculate Face Normal: (v1 - v0) x (v2 - v0)
        Vector3f v0 = meshVertices[faceIndices[0]];
        Vector3f v1 = meshVertices[faceIndices[1]];
        Vector3f v2 = meshVertices[faceIndices[2]];
        Vector3f normalLocal = (v1 - v0).cross(v2 - v0).normalized();

        // Triangulate the face (fan triangulation for convex polygons)
        for (size_t i = 1; i < faceIndices.size() - 1; ++i)
        {
            meshVerts.push_back({meshVertices[faceIndices[0]], normalLocal});
            meshVerts.push_back({meshVertices[faceIndices[i]], normalLocal});
            meshVerts.push_back({meshVertices[faceIndices[i + 1]], normalLocal});
        }
    }

    // Build model matrix
    Matrix4f modelMatrix = Matrix4f::Identity();
    modelMatrix.block<3, 3>(0, 0) = R;
    modelMatrix.block<3, 1>(0, 3) = p;

    // Draw solid mesh
    g_Renderer->drawMesh(meshVerts, modelMatrix, Vector3f(0.6f, 0.6f, 0.6f));

    // 2. Build wireframe edges
    std::vector<LineVertex> wireframeVerts;
    wireframeVerts.reserve(meshFaces.size() * 8); // Estimate

    Vector3f black(0.0f, 0.0f, 0.0f);
    for (const auto &faceIndices : meshFaces)
    {
        size_t n = faceIndices.size();
        for (size_t i = 0; i < n; ++i)
        {
            int idxA = faceIndices[i];
            int idxB = faceIndices[(i + 1) % n];

            Vector3f wa = p + R * meshVertices[idxA];
            Vector3f wb = p + R * meshVertices[idxB];

            wireframeVerts.push_back({wa, black});
            wireframeVerts.push_back({wb, black});
        }
    }

    // Draw wireframe
    g_Renderer->drawLines(wireframeVerts, 1.0f);
}

// ----------------------------------------------------------------------------
// BOX IMPLEMENTATION
// ----------------------------------------------------------------------------

Box::Box(Solver *solver, Vector3f size, float density, float friction, Vector3f position, Vector3f linearVel)
    : Rigid(solver, density, friction, position, linearVel), size(size)
{
    // 1. Compute Mass and Inertia Properties
    float volume = size.x() * size.y() * size.z();
    mass = volume * density;

    if (mass > 0.0f)
    {
        invMass = 1.0f / mass;
        radius = (size * 0.5f).norm();

        // Calculate Local Inertia Tensor for a Cuboid
        // I_xx = (1/12) * m * (h^2 + d^2)
        float x2 = size.x() * size.x();
        float y2 = size.y() * size.y();
        float z2 = size.z() * size.z();

        inertiaTensor.setZero();
        inertiaTensor(0, 0) = (1.0f / 12.0f) * mass * (y2 + z2);
        inertiaTensor(1, 1) = (1.0f / 12.0f) * mass * (x2 + z2);
        inertiaTensor(2, 2) = (1.0f / 12.0f) * mass * (x2 + y2);

        invInertiaTensor = inertiaTensor.inverse();
    }
    else
    {
        // Static Body (Infinite Mass)
        invMass = 0.0f;
        radius = (size * 0.5f).norm();
        inertiaTensor.setZero();
        invInertiaTensor.setZero();
    }

    // Initialize cached world inertia
    invInertiaWorld = invInertiaTensor;

    // 2. Generate Collision Mesh (8 Corners)
    Vector3f half = size * 0.5f;

    meshVertices = {
        Vector3f(-half.x(), -half.y(), -half.z()), // 0
        Vector3f(half.x(), -half.y(), -half.z()),  // 1
        Vector3f(half.x(), half.y(), -half.z()),   // 2
        Vector3f(-half.x(), half.y(), -half.z()),  // 3
        Vector3f(-half.x(), -half.y(), half.z()),  // 4
        Vector3f(half.x(), -half.y(), half.z()),   // 5
        Vector3f(half.x(), half.y(), half.z()),    // 6
        Vector3f(-half.x(), half.y(), half.z())    // 7
    };

    // 3. Generate Faces (Counter-Clockwise winding for outside normals)
    // Order matters for the cross-product in draw() to point outward
    meshFaces = {
        {0, 3, 2, 1}, // Back (-Z)
        {4, 5, 6, 7}, // Front (+Z)
        {0, 1, 5, 4}, // Bottom (-Y)
        {3, 7, 6, 2}, // Top (+Y)
        {0, 4, 7, 3}, // Left (-X)
        {1, 2, 6, 5}  // Right (+X)
    };
}