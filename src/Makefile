CC=gcc
CCFLAGS=-c -Wall -ansi -lm
LDFLAGS=-lm

TARGET=example
MAIN=$(addsuffix .o, $(TARGET))
SOURCES=pda/pda.c
OBJ=$(SOURCES:.c=.o) $(MAIN)
DEPS=pda/pda.h pda/_pda.h

MULTI_TARGET=example_multi
MULTI_OBJ=pda/pda_multi.o $(MULTI_TARGET).o
MULTI_DEPS=pda/pda_multi.h

all: $(TARGET) $(MULTI_TARGET)

$(TARGET): $(OBJ)
	$(CC) $(OBJ) -o $@ $(LDFLAGS)

$(OBJ): %.o : %.c $(DEPS)
	$(CC) -c -o $@ $< $(CCFLAGS)

$(MULTI_TARGET): $(MULTI_OBJ)
	$(CC) $(MULTI_OBJ) -o $@ $(LDFLAGS)

$(MULTI_OBJ): %.o : %.c $(MULTI_DEPS)
	$(CC) -c -O2 -o $@ $< $(CCFLAGS)

clean:
	rm -f $(TARGET) $(OBJ) $(MULTI_TARGET) $(MULTI_OBJ)
