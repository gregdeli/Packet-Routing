CC = gcc
CFLAGS = -Wall -Wextra -O2 -fopenmp
LDFLAGS = -fopenmp
LDLIBS  = -lm

TARGET = packet_routing
SRCS = main.c mesh.c block_sort.c routing.c
OBJS = $(SRCS:.c=.o)
HDRS = mesh.h block_sort.h routing.h

.PHONY: all run clean

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $^ $(LDLIBS)

%.o: %.c $(HDRS)
	$(CC) $(CFLAGS) -c $< -o $@

run: $(TARGET)
	./$(TARGET) 32 2

clean:
	rm -f $(OBJS) $(TARGET)