#ifndef TESSERACT_H
#define TESSERACT_H

#include <stddef.h>

#include "geometry.h"

/* One line segment of the hypercube wireframe. */
typedef struct {
    Vec4 a, b;
} Edge;

/* A 4D hypercube (tesseract) wireframe: 32 edges between 16 vertices. */
typedef struct {
    Edge edges[32];
    size_t count;
} Tesseract;

enum {
    AXIS_X = 0,
    AXIS_Y = 1,
    AXIS_Z = 2,
    AXIS_W = 3
};

/* Build a tesseract whose vertices sit at +/- half_size on every axis. */
void tesseract_init(Tesseract *t, int half_size);

/* Rotate every vertex in the (axis_a, axis_b) plane by angle (radians). */
void tesseract_rotate(Tesseract *t, int axis_a, int axis_b, float angle);

#endif /* TESSERACT_H */
