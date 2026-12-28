CC = gcc
CFLAGS = -Wall -Wextra -O2 -fopenmp
LDFLAGS = -fopenmp

TARGET = packet_routing
SRCS = main.c mesh.c block_sort.c routing.c
OBJS = $(SRCS:.c=.o)
HDRS = mesh.h block_sort.h routing.h

.PHONY: all run clean

all: $(TARGET)

$(TARGET): $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $^

%.o: %.c $(HDRS)
	$(CC) $(CFLAGS) -c $< -o $@

run: $(TARGET)
	./$(TARGET) 8 2 50

clean:
	rm -f $(OBJS) $(TARGET)