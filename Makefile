CC = c++
CFLAGS = -O4 -DNDEBUG -std=c++20
LDFLAGS =
LOADLIBES = -lm
CPP_FILES = alg_gh.cpp alg_oc.cpp ordered_cuts.cpp gomory_hu_wrapper.cpp check_result.cpp dimacs_reader.cpp

PROGS=gh

all: progs

clean:
	rm -f $(PROGS)


# programs
progs: $(PROGS)


gh:
	$(CC) $(CFLAGS) $(LDFLAGS) $(CPP_FILES) -o gh
	
