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
#include <iostream>

// ----------------------------------------------------------------------------
// RIGID BODY IMPLEMENTATION
// ----------------------------------------------------------------------------

Rigid::Rigid(Solver *solver, Vector3f size, float density, float friction, Vector3f position, Vector3f linearVel)
    : solver(solver), forces(nullptr), next(nullptr),
      size(size), friction(friction)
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

    // 4. Compute Mass and Inertia Properties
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

    // Initialize cached world inertia (Identity rotation initially)
    invInertiaWorld = invInertiaTensor;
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

void Rigid::draw()
{
    // Transform local box corners to world space
    Vector3f half = size * 0.5f;
    Matrix3f R = pose.orientation.toRotationMatrix();
    Vector3f p = pose.position;

    // 8 corners of the box
    Vector3f verts[8] = {
        p + R * Vector3f(-half.x(), -half.y(), -half.z()), // 0
        p + R * Vector3f(half.x(), -half.y(), -half.z()),  // 1
        p + R * Vector3f(half.x(), half.y(), -half.z()),   // 2
        p + R * Vector3f(-half.x(), half.y(), -half.z()),  // 3
        p + R * Vector3f(-half.x(), -half.y(), half.z()),  // 4
        p + R * Vector3f(half.x(), -half.y(), half.z()),   // 5
        p + R * Vector3f(half.x(), half.y(), half.z()),    // 6
        p + R * Vector3f(-half.x(), half.y(), half.z())    // 7
    };

// 6 faces defined by indices into verts (CCW winding when viewed from outside)
    static const int faces[6][4] = {
        {0, 1, 2, 3}, // -Z face (correct)
        {4, 7, 6, 5}, // +Z face (reversed)
        {0, 4, 5, 1}, // -Y face (reversed)
        {3, 7, 6, 2}, // +Y face (reversed)
        {0, 3, 7, 4}, // -X face (correct)
        {1, 5, 6, 2}  // +X face (reversed)
    };

    // Local normals corresponding to the faces array
    static const Vector3f localNormals[6] = {
        Vector3f(0.0f, 0.0f, -1.0f), // -Z
        Vector3f(0.0f, 0.0f, 1.0f),  // +Z
        Vector3f(0.0f, -1.0f, 0.0f), // -Y
        Vector3f(0.0f, 1.0f, 0.0f),  // +Y
        Vector3f(-1.0f, 0.0f, 0.0f), // -X
        Vector3f(1.0f, 0.0f, 0.0f)   // +X
    };

    // Draw Solid Faces
    glColor3f(0.6f, 0.6f, 0.6f); // Grey
    glBegin(GL_QUADS);
    for (int i = 0; i < 6; ++i)
    {
        // 1. Transform the pre-defined local normal to the world space
        Vector3f localN = localNormals[i];
        Vector3f worldN = R * localN;

        // 2. Set the world normal BEFORE drawing the vertices for the quad
        glNormal3f(worldN.x(), worldN.y(), worldN.z());

        for (int j = 0; j < 4; ++j)
        {
            Vector3f v = verts[faces[i][j]];
            glVertex3f(v.x(), v.y(), v.z());
        }
    }
    glEnd();
    // Draw Wireframe Edges
    static const int edges[12][2] = {
        {0, 1}, {1, 2}, {2, 3}, {3, 0}, // Bottom loop
        {4, 5},
        {5, 6},
        {6, 7},
        {7, 4}, // Top loop
        {0, 4},
        {1, 5},
        {2, 6},
        {3, 7} // Vertical connectors
    };

    glColor3f(0.0f, 0.0f, 0.0f); // Black
    glBegin(GL_LINES);
    for (int e = 0; e < 12; ++e)
    {
        Vector3f a = verts[edges[e][0]];
        Vector3f b = verts[edges[e][1]];
        glVertex3f(a.x(), a.y(), a.z());
        glVertex3f(b.x(), b.y(), b.z());
    }
    glEnd();
}