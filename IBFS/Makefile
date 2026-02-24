
CC = c++
CFLAGS = -O4 -DNDEBUG -std=c++20
LDFLAGS =
LOADLIBES = -lm
CPP_FILES = ibfs.cpp test_maxflow.cpp

PROGS=run

all: progs

clean:
	rm -f $(PROGS)


# programs
progs: $(PROGS)


run:
	$(CC) $(CFLAGS) $(LDFLAGS) $(CPP_FILES) -o run
	


