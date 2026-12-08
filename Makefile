CC      ?= cc
CFLAGS  ?= -O2
CFLAGS  += -std=c11 -Wall -Wextra -Wpedantic -MMD -MP
LDLIBS  := -lm

BIN      := tesseract
TEST_BIN := tests/test_render
SRCS     := $(wildcard src/*.c)
OBJS     := $(SRCS:.c=.o)
DEPS     := $(OBJS:.o=.d)

all: $(BIN)

$(BIN): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $(OBJS) $(LDLIBS)

%.o: %.c
	$(CC) $(CFLAGS) -c -o $@ $<

run: $(BIN)
	./$(BIN)

test: $(TEST_BIN)
	./$(TEST_BIN)

$(TEST_BIN): tests/test_render.c src/render.c src/tesseract.c src/render.h src/tesseract.h src/geometry.h
	$(CC) $(CFLAGS) -Isrc -o $@ tests/test_render.c src/render.c src/tesseract.c $(LDLIBS)

clean:
	$(RM) $(BIN) $(OBJS) $(DEPS) $(TEST_BIN) tests/test_render.d

-include $(DEPS)

.PHONY: all run test clean
