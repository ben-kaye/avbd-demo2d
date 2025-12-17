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

#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#define NOMINMAX
#include <windows.h>
#endif

#include <Eigen/Dense>
#include <Eigen/Geometry>
#include <vector> // Added for generic mesh data

using namespace Eigen;

// Define Vector6f for spatial vectors (not provided by Eigen by default)
typedef Matrix<float, 6, 1> Vector6f;

#define MAX_ROWS 6                // Most number of rows an individual constraint can have (2 contacts * 3 rows each)
#define PENALTY_MIN 1.0f          // Minimum penalty parameter
#define PENALTY_MAX 1000000000.0f // Maximum penalty parameter
#define COLLISION_MARGIN 0.0005f  // Margin for collision detection to avoid flickering contacts
#define STICK_THRESH 0.01f        // Position threshold for sticking contacts (ie static friction)
#define SHOW_CONTACTS true        // Whether to show contacts in the debug draw

struct Rigid;
struct Force;
struct Manifold;
struct Solver;
struct Pose;

struct Pose
{
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    Vector3f position;
    Quaternionf orientation;

    Pose() : position(Vector3f::Zero()), orientation(Quaternionf::Identity()) {}

    Pose(const Vector3f &p, const Quaternionf &q) : position(p), orientation(q) {}

    // Computes the 6-DOF difference (Error) between this pose and another.
    Vector6f getDelta(const Pose &target) const
    {
        Vector6f d;
        // Linear difference
        d.head<3>() = position - target.position;

        // Angular difference (Approximate for small angles, standard for solvers)
        Quaternionf q_diff = orientation * target.orientation.conjugate();
        float sign = (q_diff.w() >= 0.0f) ? 1.0f : -1.0f;
        d.tail<3>() = 2.0f * sign * q_diff.vec();

        return d;
    }

    // Integrates a spatial delta (velocity * dt) into the pose.
    Pose applyDelta(const Vector6f &delta) const
    {
        Pose result;
        result.position = position + delta.head<3>();

        Vector3f omega = delta.tail<3>();
        Quaternionf dq;
        dq.w() = 0.0f;
        dq.vec() = 0.5f * omega;

        // Quaternion integration: manually add coefficients since Eigen doesn't support quaternion +
        result.orientation.coeffs() = orientation.coeffs() + (dq * orientation).coeffs();
        result.orientation.normalize();
        return result;
    }
};

// ----------------------------------------------------------------------------
// RIGID BODY (Base Class)
// ----------------------------------------------------------------------------
struct Rigid
{
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    Solver *solver;
    Force *forces;
    Rigid *next;

    // Dimensions removed from here, specific shapes handle their own "size"
    float radius;   // Bounding radius for broadphase
    float friction; // Coefficient of friction

    // State
    Pose pose;     // Current P(t)
    Pose inertial; // Inertial predicted position X(t+dt)
    Pose initial;  // Initial position at start of step X(t)

    Vector6f velocity;     // V(t) - Spatial Velocity (Linear, Angular)
    Vector6f prevVelocity; // V(t-1)

    // Inertia
    float mass;
    float invMass;
    Matrix3f inertiaTensor;    // Local inertia tensor
    Matrix3f intertiaWorld;     // Cached world inertia
    Matrix3f invInertiaTensor; // Local inverse inertia
    Matrix3f invInertiaWorld;  // Cached world inverse inertia

    // Generic Collision Mesh Data (Convex Hull)
    // Vertices are stored in Local Space
    std::vector<Vector3f> meshVertices;
    // Faces store indices into meshVertices. Supports arbitrary polygon counts.
    std::vector<std::vector<int>> meshFaces;

    // Constructor updated: generic Rigid doesn't know about "size"
    Rigid(Solver *solver, float density, float friction, Vector3f position, Vector3f linearVel = Vector3f::Zero());
    virtual ~Rigid(); // Virtual destructor for inheritance

    bool constrainedTo(Rigid *other) const;

    // Virtual draw to allow subclasses to override or use generic mesh drawing
    virtual void draw();

    // Updates the World Inertia Tensor (call after integration)
    void updateInertia();

    // Helper: Get linear velocity at a specific world point (v + w x r)
    Vector3f getVelocityAtPoint(const Vector3f &worldPoint) const
    {
        Vector3f r = worldPoint - pose.position;
        return velocity.head<3>() + velocity.tail<3>().cross(r);
    }
};

// ----------------------------------------------------------------------------
// BOX (Subclass)
// ----------------------------------------------------------------------------
struct Box : public Rigid
{
    Vector3f size; // Dimensions of the box

    Box(Solver *solver, Vector3f size, float density, float friction, Vector3f position, Vector3f linearVel = Vector3f::Zero());
};

// ----------------------------------------------------------------------------
// FORCES & CONSTRAINTS
// ----------------------------------------------------------------------------

struct Force
{
    EIGEN_MAKE_ALIGNED_OPERATOR_NEW

    Solver *solver;
    Rigid *bodyA;
    Rigid *bodyB;
    Force *nextA;
    Force *nextB;
    Force *next;

    // Updated J to Vector6f to match Rigid::velocity
    Vector6f J[MAX_ROWS]; // Jacobian rows (Spatial Force vectors)
    float H[MAX_ROWS];    // Effective Mass (J * M^-1 * J^T) - usually scalar per row
    float C[MAX_ROWS];    // Constraint error/bias
    float fmin[MAX_ROWS];
    float fmax[MAX_ROWS];
    float stiffness[MAX_ROWS];
    float fracture[MAX_ROWS];
    float penalty[MAX_ROWS];
    float lambda[MAX_ROWS]; // Lagrange multiplier (accumulated impulse)

    Force(Solver *solver, Rigid *bodyA, Rigid *bodyB);
    virtual ~Force();

    void disable();

    virtual int rows() const = 0;
    virtual bool initialize() = 0;
    virtual void computeConstraint(float alpha) = 0;
    virtual void computeDerivatives(Rigid *body) = 0;
    // Compute geometric stiffness G_ij = λ⁺ * ∂²C/∂x² (Paper Eq. 17, Section 3.5)
    // Returns diagonal approximation: diag(||col_0||, ||col_1||, ..., ||col_5||)
    virtual Vector6f computeGeometricStiffness(Rigid *body, int row, float lambdaPlus) { return Vector6f::Zero(); }
    virtual void draw() const {}
};

// ----------------------------------------------------------------------------
// SPECIFIC CONSTRAINTS
// ----------------------------------------------------------------------------

struct Joint : Force
{
    Vector3f rA, rB; // Anchors in Body Frame
    Vector3f C0;
    float torqueArm;
    float restAngle;

    Joint(Solver *solver, Rigid *bodyA, Rigid *bodyB, Vector3f rA, Vector3f rB, Vector3f stiffness = {INFINITY, INFINITY, INFINITY}, float fracture = INFINITY);

    int rows() const override { return 3; }
    bool initialize() override;
    void computeConstraint(float alpha) override;
    void computeDerivatives(Rigid *body) override;
    void draw() const override;
};

struct Spring : Force
{
    Vector3f rA, rB;
    float rest;

    Spring(Solver *solver, Rigid *bodyA, Rigid *bodyB, Vector3f rA, Vector3f rB, float stiffness, float rest = -1);

    int rows() const override { return 1; }
    bool initialize() override { return true; }
    void computeConstraint(float alpha) override;
    void computeDerivatives(Rigid *body) override;
    Vector6f computeGeometricStiffness(Rigid *body, int row, float lambdaPlus) override;
    void draw() const override;
};

struct IgnoreCollision : Force
{
    IgnoreCollision(Solver *solver, Rigid *bodyA, Rigid *bodyB)
        : Force(solver, bodyA, bodyB) {}

    int rows() const override { return 0; }
    bool initialize() override { return true; }
    void computeConstraint(float alpha) override {}
    void computeDerivatives(Rigid *body) override {}
    void draw() const override {}
};

struct Motor : Force
{
    float speed;

    Motor(Solver *solver, Rigid *bodyA, Rigid *bodyB, float speed, float maxTorque);

    int rows() const override { return 1; }
    bool initialize() override { return true; }
    void computeConstraint(float alpha) override;
    void computeDerivatives(Rigid *body) override;
    void draw() const override {}
};

// ----------------------------------------------------------------------------
// MANIFOLD
// ----------------------------------------------------------------------------
struct Manifold : Force
{
    union FeaturePair
    {
        struct Edges
        {
            char inEdge1;
            char outEdge1;
            char inEdge2;
            char outEdge2;
        } e;
        int value;
    };

    enum ContactType
    {
        CONTACT_FACE_A,  // Face of body A (axis 0-2)
        CONTACT_FACE_B,  // Face of body B (axis 3-5)
        CONTACT_EDGE     // Edge-edge contact (axis 6-14)
    };

    struct Contact
    {
        EIGEN_MAKE_ALIGNED_OPERATOR_NEW
        FeaturePair feature;
        Vector3f rA;     // Contact point local to A
        Vector3f rB;     // Contact point local to B
        Vector3f normal; // World space normal

        // Precomputed Jacobian parts (Spatial Vectors)
        Vector6f JAn, JBn; // Normal direction Jacobians
        Vector6f JAt, JBt; // Tangent direction 1 (u) Jacobians
        Vector6f JAb, JBb; // Tangent direction 2 (v) Jacobians (Paper Eq. 15)

        Vector3f C0;
        bool stick;

        // Debug info
        ContactType type;
        int axisIndex; // Which axis was the separating axis (0-14)
    };

    Contact contacts[2];
    int numContacts;
    float friction;

    Manifold(Solver *solver, Rigid *bodyA, Rigid *bodyB);

    int rows() const override { return numContacts * 3; } // Normal + 2 tangents per contact (Paper Eq. 15)
    bool initialize() override;
    void computeConstraint(float alpha) override;
    void computeDerivatives(Rigid *body) override;
    void draw() const override;

    static int collide(Rigid *bodyA, Rigid *bodyB, Contact *contacts);
};

// ----------------------------------------------------------------------------
// SOLVER
// ----------------------------------------------------------------------------
struct Solver
{
    float dt;
    float gravity;
    int iterations;

    float alpha;
    float beta;
    float gamma;

    bool postStabilize;

    Rigid *bodies;
    Force *forces;

    Solver();
    ~Solver();

    Rigid *pick(Vector2f at, Vector2f &local);
    void clear();
    void defaultParams();
    void step();
    void draw();
};