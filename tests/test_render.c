/* Throwaway unit test for canvas sizing and frame composition. */
#include <assert.h>
#include <stdio.h>
#include <string.h>

#include "render.h"
#include "tesseract.h"

int main(void) {
    Tesseract model;
    tesseract_init(&model, 50);
    assert(model.count == 32);

    Canvas c;
    canvas_init(&c, 1.0f);

    /* Unknown size: no change, no crash. */
    assert(!canvas_sync_size(&c, 0, 0));

    /* 40x120 terminal, square cells: 37x37 grid (two header rows + spare). */
    assert(canvas_sync_size(&c, 40, 120));
    assert(c.w == 37 && c.h == 37);
    assert(!canvas_sync_size(&c, 40, 120)); /* unchanged */

    /* Non-square cells (15-wide box -> aspect 5/15): three times as many
     * columns as rows so the image still looks square. */
    canvas_free(&c);
    canvas_init(&c, 5.0f / 15.0f);
    assert(canvas_sync_size(&c, 40, 120));
    assert(c.w == 111 && c.h == 37);

    /* Terminal too small to render: grid collapses, fallback message. */
    canvas_free(&c);
    canvas_init(&c, 1.0f);
    assert(canvas_sync_size(&c, 3, 5));
    assert(c.w == 0 && c.h == 0);
    canvas_render(&c, &model, true, 60.0f, 0.8f);
    assert(c.frame_len == 3 && memcmp(c.frame, "\033[H", 3) == 0);

    assert(canvas_sync_size(&c, 10, 30));
    canvas_render(&c, &model, true, 60.0f, 0.8f);
    assert(c.frame_len == strlen("\033[HToo small :(\n"));
    assert(memcmp(c.frame, "\033[HToo small :(\n", c.frame_len) == 0);

    /* Normal render: header, one '|' per grid cell column, all rows. */
    assert(canvas_sync_size(&c, 40, 120));
    canvas_render(&c, &model, true, 60.0f, 0.8f);
    assert(strstr(c.frame, "4D Tesseract in console") != NULL);
    unsigned bar_count = 0, line_count = 0;
    for (size_t i = 0; i < c.frame_len; ++i) {
        if (c.frame[i] == '|') {
            ++bar_count;
        }
        if (c.frame[i] == '\n') {
            ++line_count;
        }
    }
    assert(bar_count == c.h);
    assert(line_count == 2 + c.h); /* two header lines + grid rows */

    /* Orthographic mode must also compose a valid frame. */
    canvas_render(&c, &model, false, 60.0f, 0.8f);
    assert(strstr(c.frame, "4D Tesseract in console") != NULL);

    /* Repeated renders must not grow buffers or leak (ASAN run checks). */
    for (int i = 0; i < 1000; ++i) {
        canvas_render(&c, &model, true, 60.0f, 0.8f);
    }

    canvas_free(&c);
    printf("render tests OK\n");
    return 0;
}
