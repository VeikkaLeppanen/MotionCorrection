#pragma once

#include "nibrary.h"

/* 
    These are lightweight wrappers around nibrary's vector math functions
    to provide basic 3D vector and matrix operations needed for rendering,
    avoid heavy dependencies, and keep code clean.
*/

// A comprehensive 3D vector struct that uses nibrary functions and provides QVector3D-compatible interface.
struct Vec3 {
    float data[3] = {0, 0, 0};

    Vec3() = default;
    Vec3(float x, float y, float z) {
        data[0] = x; data[1] = y; data[2] = z;
    }

    // Array access operators
    float& operator[](int i) { return data[i]; }
    const float& operator[](int i) const { return data[i]; }

    // QVector3D-compatible interface
    float x() const  { return data[0]; }
    float y() const  { return data[1]; }
    float z() const  { return data[2]; }
    
    void setX(float x) { data[0] = x; }
    void setY(float y) { data[1] = y; }
    void setZ(float z) { data[2] = z; }
    
    // Utility methods
    bool isNaN() const { return std::isnan(data[0]) || std::isnan(data[1]) || std::isnan(data[2]); }
    void normalize() { NIBR::normalize(data); }
    float length() const { return NIBR::norm(data); }

    // Vector operations using nibrary functions
    static Vec3 cross(const Vec3& a, const Vec3& b) {
        Vec3 result;
        NIBR::cross(result.data, a.data, b.data);
        return result;
    }
    
    // Arithmetic operators
    Vec3 operator+(const Vec3& other) const {
        Vec3 result;
        NIBR::vec3add(result.data, data, other.data);
        return result;
    }
    
    Vec3 operator-(const Vec3& other) const {
        Vec3 result;
        NIBR::vec3sub(result.data, data, other.data);
        return result;
    }
    
    Vec3 operator*(float scalar) const {
        Vec3 result = *this;
        NIBR::vec3scale(result.data, scalar);
        return result;
    }
    
    Vec3 operator/(float scalar) const {
        Vec3 result = *this;
        NIBR::vec3scale(result.data, 1.0f / scalar);
        return result;
    }
    
    // Assignment operators
    Vec3& operator+=(const Vec3& other) {
        NIBR::vec3add(data, data, other.data);
        return *this;
    }
    
    Vec3& operator-=(const Vec3& other) {
        NIBR::vec3sub(data, data, other.data);
        return *this;
    }
    
    Vec3& operator*=(float scalar) {
        NIBR::vec3scale(data, scalar);
        return *this;
    }
    
    Vec3& operator/=(float scalar) {
        NIBR::vec3scale(data, 1.0f / scalar);
        return *this;
    }
};

// Simple Quaternion struct that mimics QQuaternion interface but without Qt dependency
struct Quaternion {
    float m_w, m_x, m_y, m_z;  // w is scalar part, x,y,z are vector part
    
    Quaternion() : m_w(1.0f), m_x(0.0f), m_y(0.0f), m_z(0.0f) {} // Identity quaternion
    Quaternion(float w, float x, float y, float z) : m_w(w), m_x(x), m_y(y), m_z(z) {}
    
    // QQuaternion-compatible interface
    float scalar() const { return m_w; }
    float x() const { return m_x; }
    float y() const { return m_y; }
    float z() const { return m_z; }
    
    void setScalar(float w) { m_w = w; }
    void setX(float x) { m_x = x; }
    void setY(float y) { m_y = y; }
    void setZ(float z) { m_z = z; }
    
    // Quaternion operations
    float length() const { 
        return std::sqrt(m_w * m_w + m_x * m_x + m_y * m_y + m_z * m_z); 
    }
    
    Quaternion normalized() const {
        float len = length();
        if (len > 0.0f) {
            return Quaternion(m_w / len, m_x / len, m_y / len, m_z / len);
        }
        return *this;
    }
    
    Quaternion conjugated() const {
        return Quaternion(m_w, -m_x, -m_y, -m_z);
    }
    
    // Quaternion multiplication
    Quaternion operator*(const Quaternion& other) const {
        return Quaternion(
            m_w * other.m_w - m_x * other.m_x - m_y * other.m_y - m_z * other.m_z,
            m_w * other.m_x + m_x * other.m_w + m_y * other.m_z - m_z * other.m_y,
            m_w * other.m_y - m_x * other.m_z + m_y * other.m_w + m_z * other.m_x,
            m_w * other.m_z + m_x * other.m_y - m_y * other.m_x + m_z * other.m_w
        );
    }
    
    // Rotate a vector using this quaternion
    Vec3 rotatedVector(const Vec3& vector) const {
        // Using the formula: v' = q * v * q*
        // Where v is treated as a pure quaternion (0, v.x, v.y, v.z)
        Quaternion vecQuat(0.0f, vector.x(), vector.y(), vector.z());
        Quaternion result = (*this) * vecQuat * this->conjugated();
        return Vec3(result.x(), result.y(), result.z());
    }

    // Create quaternion from basis vectors (columns of rotation matrix)
    static Quaternion fromBasis(const Vec3& x, const Vec3& y, const Vec3& z) {
        float m[3][3];
        m[0][0] = x.x(); m[0][1] = y.x(); m[0][2] = z.x();
        m[1][0] = x.y(); m[1][1] = y.y(); m[1][2] = z.y();
        m[2][0] = x.z(); m[2][1] = y.z(); m[2][2] = z.z();
        
        float trace = m[0][0] + m[1][1] + m[2][2];
        Quaternion q;
        
        if (trace > 0) {
            float s = 0.5f / std::sqrt(trace + 1.0f);
            q.m_w = 0.25f / s;
            q.m_x = (m[2][1] - m[1][2]) * s;
            q.m_y = (m[0][2] - m[2][0]) * s;
            q.m_z = (m[1][0] - m[0][1]) * s;
        } else {
            if (m[0][0] > m[1][1] && m[0][0] > m[2][2]) {
                float s = 2.0f * std::sqrt(1.0f + m[0][0] - m[1][1] - m[2][2]);
                q.m_w = (m[2][1] - m[1][2]) / s;
                q.m_x = 0.25f * s;
                q.m_y = (m[0][1] + m[1][0]) / s;
                q.m_z = (m[0][2] + m[2][0]) / s;
            } else if (m[1][1] > m[2][2]) {
                float s = 2.0f * std::sqrt(1.0f + m[1][1] - m[0][0] - m[2][2]);
                q.m_w = (m[0][2] - m[2][0]) / s;
                q.m_x = (m[0][1] + m[1][0]) / s;
                q.m_y = 0.25f * s;
                q.m_z = (m[1][2] + m[2][1]) / s;
            } else {
                float s = 2.0f * std::sqrt(1.0f + m[2][2] - m[0][0] - m[1][1]);
                q.m_w = (m[1][0] - m[0][1]) / s;
                q.m_x = (m[0][2] + m[2][0]) / s;
                q.m_y = (m[1][2] + m[2][1]) / s;
                q.m_z = 0.25f * s;
            }
        }
        return q.normalized();
    }
};

// A 4x4 matrix struct that uses nibrary functions.
struct Mat4 {
    float data[4][4] = {{0}};

    Mat4() { identity(); }

    float* operator[](int i) { return data[i]; }
    const float* operator[](int i) const { return data[i]; }

    void identity() {
        std::memset(data, 0, sizeof(data));
        data[0][0] = data[1][1] = data[2][2] = data[3][3] = 1.0f;
    }

    // Implementation of lookAt using nibrary's vector functions
    static Mat4 lookAt(const Vec3& eye, const Vec3& center, const Vec3& up) {
        Mat4 m;
        Vec3 f = center - eye;
        f.normalize();
        Vec3 s = Vec3::cross(f, up);
        s.normalize();
        Vec3 u = Vec3::cross(s, f);

        m[0][0] = s[0]; m[0][1] = s[1]; m[0][2] = s[2];
        m[1][0] = u[0]; m[1][1] = u[1]; m[1][2] = u[2];
        m[2][0] = -f[0];m[2][1] = -f[1];m[2][2] = -f[2];
        m[0][3] = -NIBR::dot(s.data, eye.data);
        m[1][3] = -NIBR::dot(u.data, eye.data);
        m[2][3] = NIBR::dot(f.data, eye.data);
        return m;
    }

    // Standard perspective projection matrix
    static Mat4 perspective(float fov, float aspect, float nearPlane, float farPlane) {
        Mat4 m;
        float tanHalfFovy = tan(NIBR::deg2rad(fov) / 2.0f);
        m.identity();
        m[0][0] = 1.0f / (aspect * tanHalfFovy);
        m[1][1] = 1.0f / (tanHalfFovy);
        m[2][2] = -(farPlane + nearPlane) / (farPlane - nearPlane);
        m[2][3] = -(2.0f * farPlane * nearPlane) / (farPlane - nearPlane);
        m[3][2] = -1.0f;
        m[3][3] = 0.0f;
        return m;
    }

    // Matrix inverse using nibrary's inverseAffine
    static Mat4 inverse(const Mat4& m) {
        Mat4 inv;
        NIBR::inverseAffine(m.data, inv.data);
        return inv;
    }
    
    // Matrix multiplication
    Mat4 operator*(const Mat4& other) const {
        Mat4 result;
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                result[i][j] = 0;
                for (int k = 0; k < 4; k++) {
                    result[i][j] += data[i][k] * other.data[k][j];
                }
            }
        }
        return result;
    }
    
    // Matrix assignment multiplication
    Mat4& operator*=(const Mat4& other) {
        *this = *this * other;
        return *this;
    }
    
    // Instance inverse method
    Mat4 inverted() const {
        return inverse(*this);
    }
    
    // Set to identity matrix
    void setToIdentity() {
        identity();
    }
    
    // Access element (i, j) - const version
    float operator()(int i, int j) const {
        return data[i][j];
    }
    
    // Access element (i, j) - non-const version
    float& operator()(int i, int j) {
        return data[i][j];
    }

    // Check if matrix is identity
    bool isIdentity() const {
        const float epsilon = 1e-6f;
        for (int i = 0; i < 4; i++) {
            for (int j = 0; j < 4; j++) {
                float expected = (i == j) ? 1.0f : 0.0f;
                if (std::abs(data[i][j] - expected) > epsilon) {
                    return false;
                }
            }
        }
        return true;
    }

};

// Apply a 4x4 transformation matrix to a 4D vector
inline void applyMat4Transform(const Mat4& M, const float v_in[4], float v_out[4]) {
    v_out[0] = v_in[0]*M[0][0] + v_in[1]*M[0][1] + v_in[2]*M[0][2] + v_in[3]*M[0][3];
    v_out[1] = v_in[0]*M[1][0] + v_in[1]*M[1][1] + v_in[2]*M[1][2] + v_in[3]*M[1][3];
    v_out[2] = v_in[0]*M[2][0] + v_in[1]*M[2][1] + v_in[2]*M[2][2] + v_in[3]*M[2][3];
    v_out[3] = v_in[0]*M[3][0] + v_in[1]*M[3][1] + v_in[2]*M[3][2] + v_in[3]*M[3][3];
}

// Apply a 4x4 transformation matrix to a 4D vector
inline void applyMat4Transform(Vec3 v_in, const Mat4& M, Vec3& v_out) {
    v_out.data[0] = v_in.data[0]*M[0][0] + v_in.data[1]*M[0][1] + v_in.data[2]*M[0][2] + M[0][3];
    v_out.data[1] = v_in.data[0]*M[1][0] + v_in.data[1]*M[1][1] + v_in.data[2]*M[1][2] + M[1][3];
    v_out.data[2] = v_in.data[0]*M[2][0] + v_in.data[1]*M[2][1] + v_in.data[2]*M[2][2] + M[2][3];
}

// Convert quaternion and translation to transformation matrix
inline void quaternionAndTranslation2Transformation(float *q, float *t, float R[][4]) {
    R[0][0] = q[0]*q[0]+q[1]*q[1]-q[2]*q[2]-q[3]*q[3];
    R[1][0] = 2*(q[1]*q[2]+q[0]*q[3]);
    R[2][0] = 2*(q[1]*q[3]-q[0]*q[2]);
    R[0][1] = 2*(q[1]*q[2]-q[0]*q[3]);
    R[1][1] = q[0]*q[0]-q[1]*q[1]+q[2]*q[2]-q[3]*q[3];
    R[2][1] = 2*(q[2]*q[3]+q[0]*q[1]);
    R[0][2] = 2*(q[1]*q[3]+q[0]*q[2]);
    R[1][2] = 2*(q[2]*q[3]-q[0]*q[1]);
    R[2][2] = q[0]*q[0]-q[1]*q[1]-q[2]*q[2]+q[3]*q[3];
    R[0][3] = t[0];
    R[1][3] = t[1];
    R[2][3] = t[2];
}

inline Vec3 quaternionToEulerAngles(const Quaternion& q) {
    // Convert quaternion to Euler angles in degrees
    
    float w = q.scalar();
    float x = q.x();
    float y = q.y();
    float z = q.z();
    
    // Normalize quaternion to avoid numerical issues
    float length = std::sqrt(w*w + x*x + y*y + z*z);
    if (length > 0.0001f) {
        w /= length; x /= length; y /= length; z /= length;
    }
    
    // Calculate Euler angles
    float X = std::atan2(2.0f * (w*x + y*z), 1.0f - 2.0f * (x*x + y*y));
    float Y = std::asin(std::max(-1.0f, std::min(1.0f, 2.0f * (w*y - z*x))));
    float Z = std::atan2(2.0f * (w*z + x*y), 1.0f - 2.0f * (y*y + z*z));
    
    // Convert from radians to degrees
    X = X * 180.0f / M_PI;
    Y = Y * 180.0f / M_PI;
    Z = Z * 180.0f / M_PI;
    
    // Return in XYZ order: (X-rotation, Y-rotation, Z-rotation)
    return Vec3(X, Y, Z);
}

// Convert Mat4 rotation matrix to Quaternion
inline Quaternion matrixToQuaternion(const Mat4& m) {
    float trace = m[0][0] + m[1][1] + m[2][2];
    Quaternion q;
    
    if (trace > 0.0f) {
        float s = std::sqrt(trace + 1.0f) * 2.0f; // s = 4 * qw
        q.setScalar(0.25f * s);
        q.setX((m[2][1] - m[1][2]) / s);
        q.setY((m[0][2] - m[2][0]) / s);
        q.setZ((m[1][0] - m[0][1]) / s);
    } else if (m[0][0] > m[1][1] && m[0][0] > m[2][2]) {
        float s = 2.0f * std::sqrt(1.0f + m[0][0] - m[1][1] - m[2][2]);
        q.setScalar((m[2][1] - m[1][2]) / s);
        q.setX(0.25f * s);
        q.setY((m[0][1] + m[1][0]) / s);
        q.setZ((m[0][2] + m[2][0]) / s);
    } else if (m[1][1] > m[2][2]) {
        float s = 2.0f * std::sqrt(1.0f + m[1][1] - m[0][0] - m[2][2]);
        q.setScalar((m[0][2] - m[2][0]) / s);
        q.setX((m[0][1] + m[1][0]) / s);
        q.setY(0.25f * s);
        q.setZ((m[1][2] + m[2][1]) / s);
    } else {
        float s = 2.0f * std::sqrt(1.0f + m[2][2] - m[0][0] - m[1][1]);
        q.setScalar((m[1][0] - m[0][1]) / s);
        q.setX((m[0][2] + m[2][0]) / s);
        q.setY((m[1][2] + m[2][1]) / s);
        q.setZ(0.25f * s);
    }
    
    return q.normalized();
}