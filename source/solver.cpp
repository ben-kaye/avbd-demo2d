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
#include <algorithm>
#include <iostream>

// Helper to clamp values
template <typename T>
T clamp(T n, T lower, T upper)
{
    return std::max(lower, std::min(n, upper));
}

// Helper for sign
template <typename T>
T sign(T val)
{
    return (T(0) < val) - (val < T(0));
}

Solver::Solver()
    : bodies(nullptr), forces(nullptr)
{
    defaultParams();
}

Solver::~Solver()
{
    clear();
}

Rigid *Solver::pick(Vector2f at, Vector2f &local)
{
    // Find which body is at the given point (Assuming 'at' is in XY plane)
    Vector3f worldPoint(at.x(), at.y(), 0.0f);

    for (Rigid *body = bodies; body != nullptr; body = body->next)
    {
        // Transform world point to local space: R^T * (P_world - P_body)
        Vector3f local3D = body->pose.orientation.conjugate() * (worldPoint - body->pose.position);

        // Check AABB if it is a Box
        if (Box *box = dynamic_cast<Box *>(body))
        {
            if (local3D.x() >= -box->size.x() * 0.5f && local3D.x() <= box->size.x() * 0.5f &&
                local3D.y() >= -box->size.y() * 0.5f && local3D.y() <= box->size.y() * 0.5f)
            {
                local = Vector2f(local3D.x(), local3D.y());
                return body;
            }
        }
        else
        {
            // Fallback for generic bodies: Simple bounding radius check
            // (Since we don't have GJK point-test for generic convex hull implemented here)
            if (local3D.squaredNorm() <= body->radius * body->radius)
            {
                local = Vector2f(local3D.x(), local3D.y());
                return body;
            }
        }
    }
    return nullptr;
}

void Solver::clear()
{
    while (forces)
    {
        Force *next = forces->next;
        delete forces;
        forces = next;
    }

    while (bodies)
    {
        Rigid *next = bodies->next;
        delete bodies;
        bodies = next;
    }
}

void Solver::defaultParams()
{
    dt = 1.0f / 60.0f;
    gravity = -10.0f;
    iterations = 10;
    beta = 10.0f;          // Paper uses β = 10 for all examples (Section 4, Table 2)
    alpha = 0.95f;         // Paper uses α = 0.95 (Section 3.6) - prevents explosive error correction
    gamma = 0.99f;         // Paper uses γ = 0.99 (Section 3.7) - warm start decay
    postStabilize = false; // Paper uses Baumgarte-like approach (α=0.95) instead of post stabilization
}

void Solver::step()
{
    // --------------------------------------------------------
    // 1. BROADPHASE (Collision Detection)
    // --------------------------------------------------------
    for (Rigid *bodyA = bodies; bodyA != nullptr; bodyA = bodyA->next)
    {
        for (Rigid *bodyB = bodyA->next; bodyB != nullptr; bodyB = bodyB->next)
        {
            // Simple bounding sphere check
            Vector3f dp_pos = bodyA->pose.position - bodyB->pose.position;
            float r = bodyA->radius + bodyB->radius;

            if (dp_pos.squaredNorm() <= r * r && !bodyA->constrainedTo(bodyB))
            {
                new Manifold(this, bodyA, bodyB);
            }
        }
    }

    // --------------------------------------------------------
    // 2. FORCE INITIALIZATION
    // --------------------------------------------------------
    Force **prevPtr = &forces;
    for (Force *force = forces; force != nullptr;)
    {
        if (!force->initialize())
        {
            Force *toDelete = force;
            *prevPtr = force->next;
            force = force->next;
            delete toDelete;
        }
        else
        {
            for (int i = 0; i < force->rows(); i++)
            {
                // Warm-start (Paper Eq. 19):
                // k^(0) = max(γ * k^t, k_start)
                // λ^(0) = αγλ^t
                // Note: λ is scaled by α to prevent energy accumulation from error correction
                force->lambda[i] = force->lambda[i] * alpha * gamma;
                force->penalty[i] = clamp(force->penalty[i] * gamma, PENALTY_MIN, PENALTY_MAX);
                force->penalty[i] = std::min(force->penalty[i], force->stiffness[i]);
            }
            prevPtr = &force->next;
            force = force->next;
        }
    }

    // --------------------------------------------------------
    // 3. INTEGRATION & WARMSTART (Predictor Step)
    // --------------------------------------------------------
    for (Rigid *body = bodies; body != nullptr; body = body->next)
    {
        // Save Initial Pose (P_n)
        body->initial = body->pose;

        // Apply Gravity to Velocity
        if (body->mass > 0)
        {
            Vector6f gravityForce = Vector6f::Zero();
            gravityForce(1) = gravity; // Y-axis gravity
            body->velocity += gravityForce * dt;
        }

        // Adaptive Warmstart: Estimate acceleration
        Vector6f accel = (body->velocity - body->prevVelocity) / dt;

        float accelExt = accel(1) * sign(gravity);
        float accelWeight = clamp(accelExt / std::abs(gravity), 0.0f, 1.0f);
        if (!std::isfinite(accelWeight))
            accelWeight = 0.0f;

        // Compute Inertial Pose (P*)
        // P* = P + V*dt + GravityCorrection
        body->inertial = body->pose.applyDelta(body->velocity * dt);

        Vector6f gravityStep = Vector6f::Zero();
        gravityStep(1) = gravity * (accelWeight * dt * dt);
        body->inertial = body->inertial.applyDelta(gravityStep);

        // Initialize current pose to the predicted inertial pose
        body->pose = body->inertial;
    }

    // --------------------------------------------------------
    // 4. MAIN SOLVER LOOP
    // --------------------------------------------------------
    int totalIterations = iterations + (postStabilize ? 1 : 0);

    for (int it = 0; it < totalIterations; it++)
    {
        float currentAlpha = alpha;
        if (postStabilize)
            currentAlpha = (it < iterations) ? 1.0f : 0.0f;

        // --- PRIMAL UPDATE (Positions) ---
        for (Rigid *body = bodies; body != nullptr; body = body->next)
        {
            if (body->mass <= 0)
                continue;

            // 1. Build Mass Matrix (6x6)
            Eigen::Matrix<float, 6, 6> M_tilde;
            M_tilde.setZero();
            float m_dt2 = body->mass / (dt * dt);
            M_tilde.topLeftCorner<3, 3>() = Matrix3f::Identity() * m_dt2;

            // I_world / dt^2
            Matrix3f R = body->pose.orientation.toRotationMatrix();
            Matrix3f I_world = R * body->inertiaTensor * R.transpose();
            M_tilde.bottomRightCorner<3, 3>() = I_world / (dt * dt);

            Eigen::Matrix<float, 6, 6> lhs = M_tilde;

            // RHS = M_tilde * (P_inertial - P_current)
            Vector6f delta = body->inertial.getDelta(body->pose);
            Vector6f rhs = M_tilde * delta;

            // 2. Accumulate Constraints
            for (Force *force = body->forces; force != nullptr; force = (force->bodyA == body) ? force->nextA : force->nextB)
            {
                force->computeConstraint(currentAlpha);
                force->computeDerivatives(body);

                for (int i = 0; i < force->rows(); i++)
                {
                    float lambdaVal = std::isinf(force->stiffness[i]) ? force->lambda[i] : 0.0f;

                    float f = clamp(force->penalty[i] * force->C[i] + lambdaVal, force->fmin[i], force->fmax[i]);

                    // rhs -= J^T * f (Paper Eq. 9: f_ij = -(k*C + λ) * ∂C/∂x)
                    rhs -= force->J[i] * f;

                    // lhs += k * J * J^T + G_ij (Paper Eq. 17)
                    lhs += (force->J[i] * force->J[i].transpose()) * force->penalty[i];

                    // Add geometric stiffness G_ij = λ⁺ * ∂²C/∂x² (diagonal approximation)
                    Vector6f geomStiff = force->computeGeometricStiffness(body, i, f);
                    for (int d = 0; d < 6; d++)
                        lhs(d, d) += geomStiff(d);
                }
            }

            // 3. Solve & Update
            Vector6f dx = lhs.ldlt().solve(rhs);
            body->pose = body->pose.applyDelta(dx);
        }

        // --- DUAL UPDATE (Lagrange Multipliers) ---
        if (it < iterations)
        {
            for (Force *force = forces; force != nullptr; force = force->next)
            {
                force->computeConstraint(currentAlpha);

                for (int i = 0; i < force->rows(); i++)
                {
                    float lambdaVal = std::isinf(force->stiffness[i]) ? force->lambda[i] : 0.0f;

                    force->lambda[i] = clamp(force->penalty[i] * force->C[i] + lambdaVal, force->fmin[i], force->fmax[i]);

                    if (std::abs(force->lambda[i]) >= force->fracture[i])
                        force->disable();

                    if (force->lambda[i] > force->fmin[i] && force->lambda[i] < force->fmax[i])
                    {
                        float increment = beta * std::abs(force->C[i]);
                        force->penalty[i] = std::min(force->penalty[i] + increment, std::min(PENALTY_MAX, force->stiffness[i]));
                    }
                }
            }
        }

        // --- VELOCITY UPDATE (Final Iteration) ---
        if (it == iterations - 1)
        {
            for (Rigid *body = bodies; body != nullptr; body = body->next)
            {
                body->prevVelocity = body->velocity;
                if (body->mass > 0)
                {
                    // V = (P_current - P_initial) / dt
                    body->velocity = body->pose.getDelta(body->initial) / dt;
                }
            }
        }
    }
}

void Solver::draw()
{
    for (Rigid *body = bodies; body != nullptr; body = body->next)
        body->draw();
    for (Force *force = forces; force != nullptr; force = force->next)
        force->draw();
}