#include <stdbool.h>
#include <stdio.h>

#include "render.h"
#include "tesseract.h"
#include "terminal.h"

#define TESSERACT_HALF_SIZE 50
#define ROTATION_SPEED 0.013f    /* radians per 1/60 s of real time */
#define FRAME_INTERVAL_US 10000  /* cap the loop at ~100 frames/s    */
#define FIELD_OF_VIEW_DEG 60.0f
#define ZOOM 0.8f

int main(void) {
    setvbuf(stdout, NULL, _IOFBF, 64 * 1024);
    terminal_init();

    float aspect = terminal_calibrate_aspect();

    Tesseract model;
    tesseract_init(&model, TESSERACT_HALF_SIZE);

    Canvas canvas;
    canvas_init(&canvas, aspect);

    unsigned rows, cols;
    terminal_size(&rows, &cols);
    canvas_sync_size(&canvas, rows, cols);
    terminal_clear();

    const bool perspective = true;
    Tesseract work = model;
    float rotation = 0.0f;
    long long previous_time = time_us();

    for (;;) {
        long long frame_start = time_us();
        float delta_time = (frame_start - previous_time) / 1000000.0f;
        previous_time = frame_start;

        /* Animate from the pristine model so rounding never accumulates. */
        work = model;
        tesseract_rotate(&work, AXIS_X, AXIS_Z, rotation);
        tesseract_rotate(&work, AXIS_Y, AXIS_W, rotation);

        terminal_size(&rows, &cols);
        if (canvas_sync_size(&canvas, rows, cols)) {
            terminal_clear();
        }

        canvas_render(&canvas, &work, perspective, FIELD_OF_VIEW_DEG, ZOOM);
        terminal_write(canvas.frame, canvas.frame_len);

        rotation += ROTATION_SPEED * delta_time * 60.0f;

        sleep_us(FRAME_INTERVAL_US - (time_us() - frame_start));
    }
}
