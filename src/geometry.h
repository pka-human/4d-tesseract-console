#ifndef GEOMETRY_H
#define GEOMETRY_H

/* Integer vector types used throughout the renderer. */

typedef struct {
    int x, y;
} Vec2;

typedef struct {
    int x, y, z;
} Vec3;

typedef struct {
    int x, y, z, w;
} Vec4;

static inline int clampi(int value, int low, int high) {
    if (value < low) {
        return low;
    }
    if (value > high) {
        return high;
    }
    return value;
}

#endif /* GEOMETRY_H */
