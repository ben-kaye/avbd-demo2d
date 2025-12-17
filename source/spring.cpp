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

Spring::Spring(Solver *solver, Rigid *bodyA, Rigid *bodyB, Vector3f rA, Vector3f rB, float stiffness, float rest)
    : Force(solver, bodyA, bodyB), rA(rA), rB(rB), rest(rest)
{
    this->stiffness[0] = stiffness;

    // Auto-calculate rest length if set to -1
    if (this->rest < 0)
    {
        Vector3f pA = bodyA->pose.position + bodyA->pose.orientation * rA;
        Vector3f pB = bodyB->pose.position + bodyB->pose.orientation * rB;
        this->rest = (pA - pB).norm();
    }
}

void Spring::computeConstraint(float alpha)
{
    // Compute World Space Anchor Points
    Vector3f pA = bodyA->pose.position + bodyA->pose.orientation * rA;
    Vector3f pB = bodyB->pose.position + bodyB->pose.orientation * rB;

    // Constraint: Current Distance - Rest Length
    // C(x) = || pA - pB || - L
    float currentDist = (pA - pB).norm();
    C[0] = currentDist - rest;
}

void Spring::computeDerivatives(Rigid *body)
{
    // Compute World Space Anchor Points and Delta Vector
    Vector3f rA_world = bodyA->pose.orientation * rA;
    Vector3f rB_world = bodyB->pose.orientation * rB;
    Vector3f pA = bodyA->pose.position + rA_world;
    Vector3f pB = bodyB->pose.position + rB_world;

    Vector3f d = pA - pB;
    float dist = d.norm();

    // Avoid division by zero if anchors overlap perfectly
    if (dist < 1e-6f)
    {
        J[0].setZero();
        return;
    }

    // Normalized direction vector (n) points from B to A
    Vector3f n = d / dist;

    // Jacobian J = [ dC/dV_linear, dC/dV_angular ]
    // dC/dpA = n
    // dC/dwA = rA x n
    // dC/dpB = -n
    // dC/dwB = -rB x n  = rB x (-n)

    if (body == bodyA)
    {
        J[0].head<3>() = n;
        J[0].tail<3>() = rA_world.cross(n);
    }
    else if (body == bodyB)
    {
        J[0].head<3>() = -n;
        J[0].tail<3>() = rB_world.cross(-n); // Equivalent to -rB_world.cross(n)
    }

    // Clear Hessian (Effective mass is computed dynamically in solver)
    H[0] = 0.0f;
}

void Spring::draw() const
{
    Vector3f v0 = bodyA->pose.position + bodyA->pose.orientation * rA;
    Vector3f v1 = bodyB->pose.position + bodyB->pose.orientation * rB;

    glDisable(GL_LIGHTING);
    glColor3f(0.0f, 0.0f, 0.75f); // Blue spring
    glBegin(GL_LINES);
    glVertex3f(v0.x(), v0.y(), v0.z());
    glVertex3f(v1.x(), v1.y(), v1.z());
    glEnd();
    glEnable(GL_LIGHTING);
}