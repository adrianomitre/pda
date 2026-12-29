CC=gcc
CCFLAGS=-c -Wall -ansi -lm
LDFLAGS=-lm

TARGETS=example example_confidence example_candidates
MAINS=$(addsuffix .o, $(TARGETS))
SOURCES=pda/pda.c
LIB_OBJ=$(SOURCES:.c=.o)
OBJ=$(LIB_OBJ) $(MAINS)
DEPS=pda/pda.h pda/_pda.h

all: $(TARGETS)

$(TARGETS): %: %.o $(LIB_OBJ)
	$(CC) $^ -o $@ $(LDFLAGS)

$(OBJ): %.o : %.c $(DEPS)
	$(CC) -c -o $@ $< $(CCFLAGS)

clean:
	rm -f $(TARGETS) $(OBJ)
