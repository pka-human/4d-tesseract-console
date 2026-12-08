#ifndef RENDER_H
#define RENDER_H

#include <stdbool.h>
#include <stddef.h>
#include <stdint.h>

#include "tesseract.h"

/* A character grid plus the output buffer for one composed frame. */
typedef struct {
    unsigned w, h;              /* grid size in characters                */
    unsigned term_rows, term_cols; /* last observed terminal size          */
    float aspect;               /* character cell height / width          */
    uint8_t *cells;             /* w*h shade indices into the gradient     */
    char *frame;                /* composed output for the current frame  */
    size_t frame_cap;           /* allocated size of `frame`              */
    size_t frame_len;           /* valid bytes in `frame`                 */
} Canvas;

void canvas_init(Canvas *c, float aspect);
void canvas_free(Canvas *c);

/*
 * Track the terminal size and reallocate the grid when it changes.
 * Returns true when the canvas changed; the caller should clear the
 * terminal afterwards to avoid stale output.
 */
bool canvas_sync_size(Canvas *c, unsigned rows, unsigned cols);

/* Rasterize the model and compose the next output frame into c->frame. */
void canvas_render(Canvas *c, const Tesseract *model, bool perspective,
                   float fov_deg, float zoom);

#endif /* RENDER_H */
