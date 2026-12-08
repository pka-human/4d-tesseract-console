#ifndef TERMINAL_H
#define TERMINAL_H

#include <stddef.h>

/* Prepare the terminal for ANSI output (no-op on POSIX). */
void terminal_init(void);

/* Monotonic time in microseconds. */
long long time_us(void);

/* Sleep for the given number of microseconds (no-op for non-positive values). */
void sleep_us(long long us);

/* Current terminal size in rows/columns (0/0 when unavailable). */
void terminal_size(unsigned *rows, unsigned *cols);

/* Clear the screen and move the cursor home. */
void terminal_clear(void);

/* Write a chunk of output and flush it to the terminal. */
void terminal_write(const char *data, size_t len);

/*
 * Interactive character-aspect calibration: the user stretches a square
 * until it looks square, then presses Enter. Returns the character cell
 * height/width ratio to render with.
 */
float terminal_calibrate_aspect(void);

#endif /* TERMINAL_H */
