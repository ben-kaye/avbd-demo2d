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

Joint::Joint(Solver *solver, Rigid *bodyA, Rigid *bodyB, Vector3f rA, Vector3f rB, Vector3f stiffness, float fracture)
    : Force(solver, bodyA, bodyB), rA(rA), rB(rB)
{
    // Initialize stiffness for the 3 linear axes (X, Y, Z)
    for (int i = 0; i < 3; ++i)
    {
        this->stiffness[i] = stiffness[i];
    }

    // Fracture limits (applied to Z axis usually in original, but here applied to all or specific?)
    // In a spherical joint, fracture usually applies to the magnitude of the force.
    // For compatibility with the struct layout, we'll just set defaults.
    for (int i = 0; i < 3; ++i)
    {
        this->fmax[i] = fracture;
        this->fmin[i] = -fracture;
        this->fracture[i] = fracture;
    }

    // Unused in a pure 3D Spherical Joint, but kept for struct compatibility
    this->restAngle = 0.0f;
    this->torqueArm = 0.0f;
}

bool Joint::initialize()
{
    // Compute World Space positions of the anchor points
    Vector3f pA_world = bodyA ? (bodyA->pose.position + bodyA->pose.orientation * rA) : rA;
    Vector3f pB_world = bodyB ? (bodyB->pose.position + bodyB->pose.orientation * rB) : rB;

    // C0 stores the initial error vector (vector from B's anchor to A's anchor)
    // C0 = pA - pB
    C0.head<3>() = pA_world - pB_world;

    // Check if joint is active (non-zero stiffness)
    return stiffness[0] != 0 || stiffness[1] != 0 || stiffness[2] != 0;
}

void Joint::computeConstraint(float alpha)
{
    // Current World Space positions
    Vector3f pA_world = bodyA ? (bodyA->pose.position + bodyA->pose.orientation * rA) : rA;
    Vector3f pB_world = bodyB ? (bodyB->pose.position + bodyB->pose.orientation * rB) : rB;

    // Current Error vector
    Vector3f Cn = pA_world - pB_world;

    for (int i = 0; i < rows(); i++)
    {
        // Apply alpha (VBD stability term)
        // If stiffness is infinite, we subtract alpha * initial_error to gently pull it back.
        // If stiffness is finite (soft), we generally don't subtract the initial offset
        // unless we are simulating a specific spring behavior, but VBD treats this as constraint error.

        if (std::isinf(stiffness[i]))
            C[i] = Cn[i] - C0[i] * alpha;
        else
            C[i] = Cn[i];
    }
}

void Joint::computeDerivatives(Rigid *body)
{
    // Calculate arm vectors in World Space
    Vector3f rA_world = bodyA ? (bodyA->pose.orientation * rA) : Vector3f::Zero();
    Vector3f rB_world = bodyB ? (bodyB->pose.orientation * rB) : Vector3f::Zero();

    // The constraint is: C = (pA + rA) - (pB + rB) = 0
    // Time derivative:  dC/dt = (vA + wA x rA) - (vB + wB x rB)

    // We compute derivatives for the passed 'body'

    if (body == bodyA)
    {
        // J_A maps [vA, wA] -> dC/dt
        // Term: + (vA + wA x rA)
        // Linear part: Identity (for each axis)
        // Angular part: Cross product matrix of rA_world (technically -skew(rA))
        // Scalar row J_i = [axis_i, (rA x axis_i)] (since w . (r x axis) = axis . (w x r))

        // Row 0: X-axis
        J[0].head<3>() = Vector3f::UnitX();
        J[0].tail<3>() = rA_world.cross(Vector3f::UnitX()); // = (rA x i)

        // Row 1: Y-axis
        J[1].head<3>() = Vector3f::UnitY();
        J[1].tail<3>() = rA_world.cross(Vector3f::UnitY());

        // Row 2: Z-axis
        J[2].head<3>() = Vector3f::UnitZ();
        J[2].tail<3>() = rA_world.cross(Vector3f::UnitZ());
    }
    else if (body == bodyB)
    {
        // J_B maps [vB, wB] -> dC/dt
        // Term: - (vB + wB x rB)
        // Linear part: -Identity
        // Angular part: -Cross product of rB
        // Scalar row J_i = [-axis_i, -(rB x axis_i)] = [-axis_i, (axis_i x rB)]

        // Row 0: X-axis
        J[0].head<3>() = -Vector3f::UnitX();
        J[0].tail<3>() = -rB_world.cross(Vector3f::UnitX());

        // Row 1: Y-axis
        J[1].head<3>() = -Vector3f::UnitY();
        J[1].tail<3>() = -rB_world.cross(Vector3f::UnitY());

        // Row 2: Z-axis
        J[2].head<3>() = -Vector3f::UnitZ();
        J[2].tail<3>() = -rB_world.cross(Vector3f::UnitZ());
    }
}

void Joint::draw() const
{
    // Calculate World Space positions for drawing
    Vector3f v0 = bodyA ? (bodyA->pose.position + bodyA->pose.orientation * rA) : rA;
    Vector3f v1 = bodyB ? (bodyB->pose.position + bodyB->pose.orientation * rB) : rB;

    glDisable(GL_LIGHTING);
    glColor3f(0.0f, 0.8f, 0.0f); // Green for joints
    glLineWidth(2.0f);

    glBegin(GL_LINES);
    glVertex3f(v0.x(), v0.y(), v0.z());
    glVertex3f(v1.x(), v1.y(), v1.z());
    glEnd();

    glLineWidth(1.0f);
    glEnable(GL_LIGHTING);
}