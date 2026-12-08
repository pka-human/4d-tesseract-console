/* Expose the POSIX.1-2008 API (clock_gettime, nanosleep, termios, ...) */
#ifndef _WIN32
#ifndef _POSIX_C_SOURCE
#define _POSIX_C_SOURCE 200809L
#endif
#endif

#include "terminal.h"

#include <errno.h>
#include <stdio.h>
#include <stdlib.h>

#ifdef _WIN32
#include <conio.h>
#include <windows.h>
#else
#include <fcntl.h>
#include <sys/ioctl.h>
#include <termios.h>
#include <time.h>
#include <unistd.h>
#endif

#define POLL_INTERVAL_US 10000

#ifdef _WIN32
/* Whether the console accepted ANSI escape sequences. */
static int ansi_enabled = 1;
#endif

void terminal_init(void) {
#ifdef _WIN32
    HANDLE out = GetStdHandle(STD_OUTPUT_HANDLE);
    DWORD mode;
    if (GetConsoleMode(out, &mode)) {
        ansi_enabled = SetConsoleMode(out, mode | ENABLE_VIRTUAL_TERMINAL_PROCESSING) != 0;
    }
#endif
}

long long time_us(void) {
#ifdef _WIN32
    static LARGE_INTEGER freq;
    static int freq_ready = 0;
    if (!freq_ready) {
        QueryPerformanceFrequency(&freq);
        freq_ready = 1;
    }
    LARGE_INTEGER now;
    QueryPerformanceCounter(&now);
    return now.QuadPart * 1000000LL / freq.QuadPart;
#else
    struct timespec ts;
    clock_gettime(CLOCK_MONOTONIC, &ts);
    return (long long)ts.tv_sec * 1000000LL + ts.tv_nsec / 1000;
#endif
}

void sleep_us(long long us) {
    if (us <= 0) {
        return;
    }
#ifdef _WIN32
    Sleep((DWORD)((us + 999) / 1000));
#else
    struct timespec req = {us / 1000000, (us % 1000000) * 1000};
    nanosleep(&req, NULL);
#endif
}

void terminal_size(unsigned *rows, unsigned *cols) {
#ifdef _WIN32
    CONSOLE_SCREEN_BUFFER_INFO csbi;
    if (GetConsoleScreenBufferInfo(GetStdHandle(STD_OUTPUT_HANDLE), &csbi)) {
        *rows = (unsigned)(csbi.srWindow.Bottom - csbi.srWindow.Top + 1);
        *cols = (unsigned)(csbi.srWindow.Right - csbi.srWindow.Left + 1);
    } else {
        *rows = 0;
        *cols = 0;
    }
#else
    struct winsize w;
    if (ioctl(STDOUT_FILENO, TIOCGWINSZ, &w) == -1) {
        *rows = 0;
        *cols = 0;
    } else {
        *rows = w.ws_row;
        *cols = w.ws_col;
    }
#endif
}

void terminal_clear(void) {
    static const char seq[] = "\033[2J\033[H";
#ifdef _WIN32
    if (!ansi_enabled) {
        COORD origin = {0, 0};
        SetConsoleCursorPosition(GetStdHandle(STD_OUTPUT_HANDLE), origin);
        return;
    }
#endif
    fwrite(seq, 1, sizeof(seq) - 1, stdout);
    fflush(stdout);
}

void terminal_write(const char *data, size_t len) {
    fwrite(data, 1, len, stdout);
    fflush(stdout);
}

static void draw_calibration(unsigned height, unsigned width) {
    terminal_clear();
    fputs("Use left/right arrow keys to adjust\n"
          "the width until it looks like a square.\n"
          "Press Enter when it's right.\n\n",
          stdout);
    for (unsigned i = 0; i < height; ++i) {
        for (unsigned j = 0; j < width; ++j) {
            putchar((i == 0 || i == height - 1 || j == 0 || j == width - 1) ? '@' : '.');
        }
        putchar('\n');
    }
    fflush(stdout);
}

float terminal_calibrate_aspect(void) {
    const unsigned height = 5;
    unsigned width = 5;
    int done = 0;
    int redraw = 1;

#ifdef _WIN32
    HANDLE in = GetStdHandle(STD_INPUT_HANDLE);
    DWORD old_mode = 0;
    int raw_active = GetConsoleMode(in, &old_mode) &&
                     SetConsoleMode(in, old_mode & ~(ENABLE_LINE_INPUT | ENABLE_ECHO_INPUT));
#else
    struct termios old_term, new_term;
    int raw_active = 0;
    if (tcgetattr(STDIN_FILENO, &old_term) == 0) {
        new_term = old_term;
        new_term.c_lflag &= ~(ICANON | ECHO);
        raw_active = tcsetattr(STDIN_FILENO, TCSANOW, &new_term) == 0;
    }
    int old_flags = fcntl(STDIN_FILENO, F_GETFL, 0);
    int flags_active = old_flags != -1 &&
                       fcntl(STDIN_FILENO, F_SETFL, old_flags | O_NONBLOCK) == 0;
#endif

    while (!done) {
        if (redraw) {
            draw_calibration(height, width);
            redraw = 0;
        }
#ifdef _WIN32
        if (_kbhit()) {
            int ch = _getch();
            if (ch == 0xE0 || ch == 0x00) {
                ch = _getch();
                if (ch == 'K' && width > height) {
                    --width;
                    redraw = 1;
                } else if (ch == 'M' && width < 15) {
                    ++width;
                    redraw = 1;
                }
            } else if (ch == '\r' || ch == '\n') {
                done = 1;
            }
        }
#else
        int ch = getchar();
        if (ch == '\n' || ch == '\r') {
            done = 1;
        } else if (ch == '\033') {
            int c1 = getchar();
            int c2 = getchar();
            if (c1 == '[') {
                if (c2 == 'D' && width > height) {
                    --width;
                    redraw = 1;
                } else if (c2 == 'C' && width < 15) {
                    ++width;
                    redraw = 1;
                }
            }
        } else if (ch == EOF) {
            /* Real end of input (piped/closed stdin) means nobody can
             * calibrate: keep the default aspect and move on. EAGAIN just
             * means "no key pressed yet". */
            if (!ferror(stdin) || errno != EAGAIN) {
                done = 1;
            }
            clearerr(stdin);
        }
#endif
        if (!done) {
            sleep_us(POLL_INTERVAL_US);
        }
    }

#ifdef _WIN32
    if (raw_active) {
        SetConsoleMode(in, old_mode);
    }
#else
    if (raw_active) {
        tcsetattr(STDIN_FILENO, TCSANOW, &old_term);
    }
    if (flags_active) {
        fcntl(STDIN_FILENO, F_SETFL, old_flags);
    }
#endif

    terminal_clear();
    return (float)height / (float)width;
}
