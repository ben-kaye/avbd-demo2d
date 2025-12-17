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

Force::Force(Solver *solver, Rigid *bodyA, Rigid *bodyB)
    : solver(solver), bodyA(bodyA), bodyB(bodyB), nextA(nullptr), nextB(nullptr)
{
    // Add to solver linked list
    next = solver->forces;
    solver->forces = this;

    // Add to body linked lists
    if (bodyA)
    {
        nextA = bodyA->forces;
        bodyA->forces = this;
    }
    if (bodyB)
    {
        nextB = bodyB->forces;
        bodyB->forces = this;
    }

    // Set defaults
    for (int i = 0; i < MAX_ROWS; i++)
    {
        // J is now a 6D spatial vector (3 linear + 3 angular)
        J[i].setZero();

        // H is now a scalar effective mass (J * M^-1 * J^T)
        // Note: The solver calculates the full J*J^T matrix dynamically now,
        // but this scalar slot remains if you want to cache diagonal preconditioners later.
        H[i] = 0.0f;

        C[i] = 0.0f;
        stiffness[i] = INFINITY;
        fmax[i] = INFINITY;
        fmin[i] = -INFINITY;
        fracture[i] = INFINITY;

        penalty[i] = 0.0f;
        lambda[i] = 0.0f;
    }
}

Force::~Force()
{
    // Remove from solver linked list
    Force **p = &solver->forces;
    while (*p && *p != this)
        p = &(*p)->next;

    if (*p)
        *p = next;

    // Remove from bodyA linked list
    if (bodyA)
    {
        p = &bodyA->forces;
        while (*p && *p != this)
            p = ((*p)->bodyA == bodyA) ? &(*p)->nextA : &(*p)->nextB;

        if (*p)
            *p = nextA;
    }

    // Remove from bodyB linked list
    if (bodyB)
    {
        p = &bodyB->forces;
        while (*p && *p != this)
            p = ((*p)->bodyA == bodyB) ? &(*p)->nextA : &(*p)->nextB;

        if (*p)
            *p = nextB;
    }
}

void Force::disable()
{
    // Disable this force by clearing the relevant fields
    for (int i = 0; i < MAX_ROWS; i++)
    {
        stiffness[i] = 0.0f;
        penalty[i] = 0.0f;
        lambda[i] = 0.0f;
    }
}