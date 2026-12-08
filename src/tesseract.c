#include "tesseract.h"

#include <math.h>

#define VERTEX_COUNT 16u

/* Vertex `bits` sits at +/- half_size depending on each of its four bits. */
static Vec4 vertex(int half_size, unsigned bits) {
    Vec4 v;
    v.x = (bits & 1u) ? half_size : -half_size;
    v.y = (bits & 2u) ? half_size : -half_size;
    v.z = (bits & 4u) ? half_size : -half_size;
    v.w = (bits & 8u) ? half_size : -half_size;
    return v;
}

void tesseract_init(Tesseract *t, int half_size) {
    t->count = 0;
    for (unsigned i = 0; i < VERTEX_COUNT; ++i) {
        for (unsigned j = i + 1; j < VERTEX_COUNT; ++j) {
            unsigned diff = i ^ j;
            /* An edge joins the vertices that differ in exactly one coordinate. */
            if (diff != 0 && (diff & (diff - 1)) == 0) {
                t->edges[t->count++] = (Edge){vertex(half_size, i), vertex(half_size, j)};
            }
        }
    }
}

static void rotate_vertex(Vec4 *v, int axis_a, int axis_b, float cos_a, float sin_a) {
    int p[4] = {v->x, v->y, v->z, v->w};
    float next_a = (float)p[axis_a] * cos_a - (float)p[axis_b] * sin_a;
    float next_b = (float)p[axis_a] * sin_a + (float)p[axis_b] * cos_a;
    p[axis_a] = (int)lroundf(next_a);
    p[axis_b] = (int)lroundf(next_b);
    v->x = p[0];
    v->y = p[1];
    v->z = p[2];
    v->w = p[3];
}

void tesseract_rotate(Tesseract *t, int axis_a, int axis_b, float angle) {
    float cos_a = cosf(angle);
    float sin_a = sinf(angle);
    for (size_t i = 0; i < t->count; ++i) {
        rotate_vertex(&t->edges[i].a, axis_a, axis_b, cos_a, sin_a);
        rotate_vertex(&t->edges[i].b, axis_a, axis_b, cos_a, sin_a);
    }
}
