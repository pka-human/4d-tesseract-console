# 4D Tesseract Console

4D animated tesseract rendered in your terminal, written in C.

![animation](tesseract.gif)

## Features

- 32-edge hypercube wireframe projected **4D → 3D → 2D** with perspective divide
- depth shading with a character gradient (`@&Xx+;:,.`)
- adapts to the terminal size, with a one-time character aspect-ratio calibration
- single-buffered frame output and cursor-home redraws (no flicker)
- ~100 FPS cap with frame-time-based animation, no per-frame allocations
- portable: POSIX (Linux, macOS, BSD) and Windows (MinGW/MSVC)

## Build

```bash
make            # release build (-O2)
make run        # build and run
make test       # build and run the unit tests
make clean
```

Or compile manually:

```bash
cc -O2 -std=c11 -Wall -Wextra src/*.c -o tesseract -lm
```

## Run

```bash
./tesseract
```

On startup you are asked to stretch a square until it looks square
(left/right arrow keys, then Enter) — this calibrates the aspect ratio of
your terminal's characters so the animation isn't distorted.

Press `Ctrl + C` to quit.

## Project layout

```
src/
  main.c        main loop, timing and animation config
  geometry.h    integer vector types and helpers
  tesseract.c/h wireframe model and 4D rotations
  render.c/h    projection, line rasterization, frame composition
  terminal.c/h  terminal I/O, sizing, raw input, platform glue
tests/
  test_render.c unit tests for grid sizing and frame composition
```

## License

See [LICENSE](LICENSE).
