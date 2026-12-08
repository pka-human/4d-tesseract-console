#include "render.h"

#include <math.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

/* Shading ramp: index 0 is the closest (densest) character. */
static const char GRADIENT[] = "@&Xx+;:,. ";
#define GRADIENT_LEN ((int)(sizeof(GRADIENT) - 1))

static const char HEADER[] =
    "4D Tesseract in console. (Ctrl + C to quit)\n"
    "Written in C by pka-human, 2025.\n";
static const char TOO_SMALL_MSG[] = "\033[HToo small :(\n";

#define DEG_TO_RAD 0.01745329251994329577f
#define MIN_TERM_COLS 39u /* render only when the terminal is wider  */
#define MIN_TERM_ROWS 16u /* ... and taller than this                */

static void die(const char *msg) {
    fprintf(stderr, "Error: %s\n", msg);
    exit(EXIT_FAILURE);
}

/* --- Projection ---------------------------------------------------------- */

/* Perspective divide factor for a coordinate lying `dist` in front of the
 * eye. Matches the original 1/(1 +/- coord/dist) formulation. */
static float perspective_scale(float coord, float dist, float zoom) {
    float denominator = (coord + dist <= 0.0f) ? (dist - coord) : (coord + dist);
    return dist / denominator * zoom;
}

/* Project a 4D point down to 3D, dividing on the w axis. */
static Vec3 project_4d(Vec4 p, bool perspective, float dist, float zoom) {
    float scale = perspective ? perspective_scale((float)p.w, dist, zoom) : zoom;
    Vec3 r;
    r.x = clampi((int)lroundf((float)p.x * scale), -128, 127);
    r.y = clampi((int)lroundf((float)p.y * scale), -128, 127);
    r.z = clampi((int)lroundf((float)p.z * scale), -128, 127);
    return r;
}

/* Project a 3D point onto the character grid, dividing on the z axis. */
static Vec2 project_3d(Vec3 p, bool perspective, float dist, float zoom,
                       unsigned grid_w, unsigned grid_h) {
    float scale = perspective ? perspective_scale((float)p.z, dist, zoom) : zoom;
    float sx = (p.x / 100.0f * scale + 1.0f) / 2.0f * (float)(grid_w - 1);
    float sy = (p.y / 100.0f * scale + 1.0f) / 2.0f * (float)(grid_h - 1);
    Vec2 r;
    r.x = clampi((int)lroundf(sx), 0, (int)grid_w - 1);
    r.y = clampi((int)lroundf(sy), 0, (int)grid_h - 1);
    return r;
}

/* --- Rasterization ------------------------------------------------------- */

/* Shade for a depth value in [-100, 100]: closer means a denser character. */
static uint8_t shade_at_depth(int z) {
    z = clampi(z, -100, 100);
    int index = (int)((z + 100) / 200.0f * (GRADIENT_LEN - 1));
    return (uint8_t)clampi(index, 0, GRADIENT_LEN - 1);
}

/* Keep the densest (smallest index) shade written to a cell. */
static void plot(Canvas *c, int x, int y, int z) {
    if (x < 0 || y < 0 || (unsigned)x >= c->w || (unsigned)y >= c->h) {
        return;
    }
    uint8_t shade = shade_at_depth(z);
    uint8_t *cell = &c->cells[(unsigned)y * c->w + (unsigned)x];
    if (shade < *cell) {
        *cell = shade;
    }
}

/* 3D Bresenham with depth interpolation: the axis with the largest delta
 * drives the loop, the other two advance through error terms. */
static void draw_line(Canvas *c, int x0, int y0, int z0, int x1, int y1, int z1) {
    int delta[3] = {x1 - x0, y1 - y0, z1 - z0};
    int abs_delta[3];
    int step[3];
    for (int i = 0; i < 3; ++i) {
        abs_delta[i] = delta[i] < 0 ? -delta[i] : delta[i];
        step[i] = (delta[i] > 0) - (delta[i] < 0);
    }

    int major = 0;
    if (abs_delta[1] > abs_delta[major]) {
        major = 1;
    }
    if (abs_delta[2] > abs_delta[major]) {
        major = 2;
    }
    const int minor[2] = {(major + 1) % 3, (major + 2) % 3};

    int err[2] = {2 * abs_delta[minor[0]] - abs_delta[major],
                  2 * abs_delta[minor[1]] - abs_delta[major]};
    int cur[3] = {x0, y0, z0};

    plot(c, cur[0], cur[1], cur[2]);
    for (int i = 0; i < abs_delta[major]; ++i) {
        cur[major] += step[major];
        for (int m = 0; m < 2; ++m) {
            if (err[m] >= 0) {
                cur[minor[m]] += step[minor[m]];
                err[m] -= 2 * abs_delta[major];
            }
            err[m] += 2 * abs_delta[minor[m]];
        }
        plot(c, cur[0], cur[1], cur[2]);
    }
}

/* --- Canvas -------------------------------------------------------------- */

void canvas_init(Canvas *c, float aspect) {
    memset(c, 0, sizeof(*c));
    c->aspect = aspect > 0.0f ? aspect : 1.0f;
}

void canvas_free(Canvas *c) {
    free(c->cells);
    free(c->frame);
    memset(c, 0, sizeof(*c));
}

bool canvas_sync_size(Canvas *c, unsigned rows, unsigned cols) {
    if (rows == c->term_rows && cols == c->term_cols) {
        return false;
    }
    c->term_rows = rows;
    c->term_cols = cols;

    /* Reserve two header lines plus one spare row. */
    unsigned max_y = (rows < 4) ? 0 : rows - 3;
    unsigned max_x = (cols == 0) ? 0 : cols - 1;

    /* Largest grid with the requested character aspect that fits. */
    unsigned potential_x = (unsigned)lroundf((float)max_y / c->aspect);
    unsigned potential_y = (unsigned)lroundf((float)max_x * c->aspect);

    if (potential_x <= max_x && potential_y <= max_y) {
        c->w = potential_x;
        c->h = potential_y;
    } else if (potential_x <= max_x) {
        c->w = potential_x;
        c->h = (unsigned)lroundf((float)c->w * c->aspect);
        if (c->h > max_y) {
            c->h = max_y;
        }
    } else {
        c->h = (unsigned)lroundf((float)max_x * c->aspect);
        if (c->h > max_y) {
            c->h = max_y;
        }
        c->w = (unsigned)lroundf((float)c->h / c->aspect);
        if (c->w > max_x) {
            c->w = max_x;
        }
    }

    unsigned cell_count = c->w * c->h;
    if (cell_count == 0) {
        cell_count = 1;
    }
    uint8_t *cells = realloc(c->cells, cell_count * sizeof(*cells));
    if (cells == NULL) {
        die("failed to allocate the screen buffer");
    }
    c->cells = cells;

    /* Worst case: escape prefix + header + every row of the grid. */
    size_t frame_need = sizeof(TOO_SMALL_MSG) + sizeof(HEADER) +
                        (size_t)c->h * ((size_t)c->w + 2) + 8;
    if (frame_need > c->frame_cap) {
        char *frame = realloc(c->frame, frame_need);
        if (frame == NULL) {
            die("failed to allocate the frame buffer");
        }
        c->frame = frame;
        c->frame_cap = frame_need;
    }

    return true;
}

/* Assemble the output for one frame: home the cursor, then either a
 * fallback message or the header plus the shaded grid. */
static void compose_frame(Canvas *c) {
    char *p = c->frame;

    if (c->w == 0 || c->h == 0) {
        memcpy(p, "\033[H", 3);
        p += 3;
    } else if (c->term_cols < MIN_TERM_COLS || c->term_rows < MIN_TERM_ROWS) {
        memcpy(p, TOO_SMALL_MSG, sizeof(TOO_SMALL_MSG));
        p += sizeof(TOO_SMALL_MSG) - 1;
    } else {
        memcpy(p, "\033[H", 3);
        p += 3;
        memcpy(p, HEADER, sizeof(HEADER) - 1);
        p += sizeof(HEADER) - 1;
        for (unsigned y = 0; y < c->h; ++y) {
            const uint8_t *row = &c->cells[(size_t)y * c->w];
            for (unsigned x = 0; x < c->w; ++x) {
                *p++ = GRADIENT[row[x]];
            }
            *p++ = '|';
            *p++ = '\n';
        }
    }

    c->frame_len = (size_t)(p - c->frame);
}

void canvas_render(Canvas *c, const Tesseract *model, bool perspective,
                   float fov_deg, float zoom) {
    memset(c->cells, GRADIENT_LEN - 1, (size_t)c->w * c->h);

    if (c->w > 0 && c->h > 0) {
        /* Eye distance for the field of view; computed once per frame
         * instead of once per projected point. */
        float dist = perspective
                         ? 1.0f / tanf(fov_deg * DEG_TO_RAD / 2.0f) * 100.0f
                         : 0.0f;

        for (size_t i = 0; i < model->count; ++i) {
            const Edge *e = &model->edges[i];
            Vec3 a = project_4d(e->a, perspective, dist, zoom);
            Vec3 b = project_4d(e->b, perspective, dist, zoom);
            Vec2 pa = project_3d(a, perspective, dist, zoom, c->w, c->h);
            Vec2 pb = project_3d(b, perspective, dist, zoom, c->w, c->h);
            draw_line(c, pa.x, pa.y, a.z, pb.x, pb.y, b.z);
        }
    }

    compose_frame(c);
}
