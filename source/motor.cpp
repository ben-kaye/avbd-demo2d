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

Motor::Motor(Solver *solver, Rigid *bodyA, Rigid *bodyB, float speed, float maxTorque)
    : Force(solver, bodyA, bodyB), speed(speed)
{
    fmax[0] = maxTorque;
    fmin[0] = -maxTorque;
}

void Motor::computeConstraint(float alpha)
{
    // Constraint: Relative angular velocity along Global Z axis = speed
    // We integrate this as: (Angle_Current - Angle_Initial) = speed * dt

    float dAngleA = 0.0f;
    if (bodyA)
    {
        // Compute rotation from initial state to current state: q_diff = q_cur * q_init^-1
        Quaternionf dq = bodyA->pose.orientation * bodyA->initial.orientation.conjugate();

        // Extract rotation angle around Z-axis
        // For small steps (VBD), 2 * z component is a valid linear approximation of the angle
        float sign = (dq.w() >= 0.0f) ? 1.0f : -1.0f;
        dAngleA = 2.0f * sign * dq.z();
    }

    float dAngleB = 0.0f;
    if (bodyB)
    {
        Quaternionf dq = bodyB->pose.orientation * bodyB->initial.orientation.conjugate();
        float sign = (dq.w() >= 0.0f) ? 1.0f : -1.0f;
        dAngleB = 2.0f * sign * dq.z();
    }

    // Relative rotation change
    float deltaAngle = dAngleA - dAngleB;

    // Constraint error
    C[0] = deltaAngle - speed * solver->dt;
}

void Motor::computeDerivatives(Rigid *body)
{
    // Compute Jacobian for the desired body
    // J is a 6x1 Spatial Vector: [ Linear(3), Angular(3) ]

    if (body == bodyA)
    {
        // Apply +Torque around Z axis
        J[0].setZero();
        J[0](5) = 1.0f; // Index 5 = Angular Z
    }
    else if (body == bodyB)
    {
        // Apply -Torque around Z axis
        J[0].setZero();
        J[0](5) = -1.0f; // Index 5 = Angular Z
    }
}