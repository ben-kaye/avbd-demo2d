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
#include <algorithm>

using namespace Eigen;

// Helper to build an orthonormal basis from a normal vector
// Returns two tangents (u, v) perpendicular to n
// Required by initialize() to set up friction rows
static void computeBasis(const Vector3f &n, Vector3f &u, Vector3f &v)
{
    if (std::abs(n.x()) >= 0.57735f)
        u = Vector3f(n.y(), -n.x(), 0.0f);
    else
        u = Vector3f(0.0f, n.z(), -n.y());

    u.normalize();
    v = n.cross(u).normalized();
}

Manifold::Manifold(Solver *solver, Rigid *bodyA, Rigid *bodyB)
    : Force(solver, bodyA, bodyB), numContacts(0)
{
    // Initialize defaults for the constraint rows
    // In this implementation:
    // Row 0, 2: Normal constraints (Non-penetration)
    // Row 1, 3: Friction constraints (Tangent)
    for (int i = 0; i < MAX_ROWS; ++i)
    {
        fmax[i] = 0.0f;
        fmin[i] = -INFINITY;
        lambda[i] = 0.0f;
        penalty[i] = 0.0f;
    }
}

bool Manifold::initialize()
{
    // 1. Calculate combined friction
    friction = std::sqrt(bodyA->friction * bodyB->friction);

    // 2. Backup previous frame's warm-start data
    Contact oldContacts[2];
    float oldPenalty[4];
    float oldLambda[4];
    bool oldStick[2];
    int oldNumContacts = numContacts;

    for (int i = 0; i < 2; ++i)
    {
        oldContacts[i] = contacts[i];
        oldStick[i] = contacts[i].stick;
    }
    for (int i = 0; i < 4; ++i)
    {
        oldPenalty[i] = penalty[i];
        oldLambda[i] = lambda[i];
    }

    // 3. Run Collision Detection (SAT/Clipping)
    // This calls the static collide() function you already implemented
    numContacts = collide(bodyA, bodyB, contacts);

    // 4. Warm-start: Match new contacts to old ones based on feature IDs
    for (int i = 0; i < numContacts; i++)
    {
        // Default to zero
        penalty[i * 2 + 0] = penalty[i * 2 + 1] = 0.0f;
        lambda[i * 2 + 0] = lambda[i * 2 + 1] = 0.0f;

        for (int j = 0; j < oldNumContacts; j++)
        {
            if (contacts[i].feature.value == oldContacts[j].feature.value)
            {
                // Feature matched: Copy accumulated impulses (lambda) and penalty stiffness
                penalty[i * 2 + 0] = oldPenalty[j * 2 + 0]; // Normal
                penalty[i * 2 + 1] = oldPenalty[j * 2 + 1]; // Tangent
                lambda[i * 2 + 0] = oldLambda[j * 2 + 0];
                lambda[i * 2 + 1] = oldLambda[j * 2 + 1];
                contacts[i].stick = oldStick[j];

                // If it was sticking previously, assume the contact points haven't drifted
                // This improves stability for static stacking
                if (oldStick[j])
                {
                    contacts[i].rA = oldContacts[j].rA;
                    contacts[i].rB = oldContacts[j].rB;
                }
            }
        }
    }

    // 5. Precompute Jacobians (Spatial Vectors)
    for (int i = 0; i < numContacts; i++)
    {
        Vector3f n = contacts[i].normal; // Normal A->B
        Vector3f rA = contacts[i].rA;    // Offset from COM A to contact
        Vector3f rB = contacts[i].rB;    // Offset from COM B to contact

        // Compute tangent direction 'u' for friction
        Vector3f u, v;
        computeBasis(n, u, v);

        // --- Row 0: Normal Constraint (Non-penetration) ---
        // Spatial Jacobian: J_A = [-n, -(rA x n)], J_B = [n, (rB x n)]
        contacts[i].JAn.head<3>() = -n;
        contacts[i].JAn.tail<3>() = -rA.cross(n);
        contacts[i].JBn.head<3>() = n;
        contacts[i].JBn.tail<3>() = rB.cross(n);

        // --- Row 1: Friction Constraint (Tangent) ---
        // Spatial Jacobian: J_A = [-u, -(rA x u)], J_B = [u, (rB x u)]
        contacts[i].JAt.head<3>() = -u;
        contacts[i].JAt.tail<3>() = -rA.cross(u);
        contacts[i].JBt.head<3>() = u;
        contacts[i].JBt.tail<3>() = rB.cross(u);
    }

    return numContacts > 0;
}

void Manifold::computeConstraint(float alpha)
{
    for (int i = 0; i < numContacts; i++)
    {
        // Retrieve 6DOF displacement vectors (Linear + Angular) from Initial Pose
        Vector6f dpA = bodyA->pose.getDelta(bodyA->initial);
        Vector6f dpB = bodyB->pose.getDelta(bodyB->initial);

        // --- 1. Normal Constraint (Index 2*i) ---
        // C = C0 + J * dx
        // C0.x is the penetration depth calculated in collide()
        float C_normal = contacts[i].C0.x() * (1.0f - alpha);
        C_normal += contacts[i].JAn.dot(dpA) + contacts[i].JBn.dot(dpB);
        C[i * 2 + 0] = C_normal;

        // --- 2. Friction Constraint (Index 2*i + 1) ---
        // C0.y is typically 0.0
        float C_friction = contacts[i].C0.y() * (1.0f - alpha);
        C_friction += contacts[i].JAt.dot(dpA) + contacts[i].JBt.dot(dpB);
        C[i * 2 + 1] = C_friction;

        // --- 3. Update Friction Limits (Coulomb Model) ---
        // Friction limit is proportional to the normal force (lambda)
        float normalImpulse = std::abs(lambda[i * 2 + 0]);
        float frictionBound = normalImpulse * friction;

        // Apply limits to the Friction Row
        fmax[i * 2 + 1] = frictionBound;
        fmin[i * 2 + 1] = -frictionBound;

        // Apply limits to the Normal Row (only pushes, never pulls)
        fmin[i * 2 + 0] = 0.0f;
        fmax[i * 2 + 0] = INFINITY;

        // --- 4. Check Sticking State ---
        // If the friction force is within the static friction cone (and movement is small), mark as sticking
        contacts[i].stick = (std::abs(lambda[i * 2 + 1]) < frictionBound) &&
                            (std::abs(contacts[i].C0.y()) < STICK_THRESH);
    }
}

void Manifold::computeDerivatives(Rigid *body)
{
    // Populate the flattened 'J' array used by the Solver main loop
    for (int i = 0; i < numContacts; i++)
    {
        if (body == bodyA)
        {
            J[i * 2 + 0] = contacts[i].JAn; // Normal Row
            J[i * 2 + 1] = contacts[i].JAt; // Friction Row
        }
        else if (body == bodyB)
        {
            J[i * 2 + 0] = contacts[i].JBn;
            J[i * 2 + 1] = contacts[i].JBt;
        }
    }
}

void Manifold::draw() const
{
    if (!SHOW_CONTACTS)
        return;

    glDisable(GL_LIGHTING);
    glColor3f(1.0f, 0.0f, 0.0f); // Red contact points
    glPointSize(6.0f);
    glBegin(GL_POINTS);

    for (int i = 0; i < numContacts; i++)
    {
        // Visualize the contact points in World Space
        Vector3f pA = bodyA->pose.position + contacts[i].rA;
        Vector3f pB = bodyB->pose.position + contacts[i].rB;

        // Draw points on both bodies (should be coincident ideally)
        glVertex3f(pA.x(), pA.y(), pA.z());
        glVertex3f(pB.x(), pB.y(), pB.z());
    }
    glEnd();
    glPointSize(1.0f);
    glEnable(GL_LIGHTING);
}