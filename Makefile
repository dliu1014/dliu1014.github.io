CC ?= cc
CFLAGS ?= -O2 -g
CFLAGS += -std=c11
CPPFLAGS += -DGL_SILENCE_DEPRECATION
LDLIBS += -framework OpenGL -framework GLUT -lm

SRCS = main.c store_data.c user.c hybroid.c display.c superquadric.c element.c \
       deformation.c forces.c constraint_forces.c linear_LU_system_solver.c dynamics.c read-data.c intersection.c
OBJS = $(SRCS:.c=.o)
DEPS = $(OBJS:.o=.d)

.PHONY: all clean clobber
all: suq

suq: $(OBJS)
	$(CC) $(LDFLAGS) -o $@ $(OBJS) $(LDLIBS)

%.o: %.c
	$(CC) $(CPPFLAGS) $(CFLAGS) -MMD -MP -c -o $@ $<

clean:
	rm -f $(OBJS) $(DEPS)

clobber: clean
	rm -f suq

-include $(DEPS)
