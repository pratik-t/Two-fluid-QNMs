FC     = gfortran
FFLAGS = -march=native -O3 -floop-nest-optimize -fopenmp -fno-strict-aliasing
BUILD  = BUILD
EXEC   = Main

# Listed in module dependency order: do not reorder
SRC = MATH/odepack_common.f90 MATH/odepack_interface.f90 MATH/odepack_mod.f90 \
      MATH/odepack.f MATH/odepack_sub1.f MATH/odepack_sub2.f \
      IO.f90 Osc_dark.f90 TOV_dark.f90 Main.f90

.PHONY: all run setup clean

all: run

$(EXEC): $(SRC)
	mkdir -p $(BUILD)
	$(FC) $(FFLAGS) -J$(BUILD) $(SRC) -o $@ -llapack -lblas

setup:
	mkdir -p DATA/EOS
	cp -n "OLD DATA/EOS/"* DATA/EOS/ 2>/dev/null || true

run: $(EXEC) setup
	./$(EXEC)

clean:
	rm -rf $(BUILD) $(EXEC)