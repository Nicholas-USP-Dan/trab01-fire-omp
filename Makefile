CC=gcc
CFLAGS=-std=c99 -fopenmp -O2

.PHONY: all test submit relatorio

all: fire_seq fire_omp fire_mpi_omp

submit1: fire_seq fire_omp
	zip entrega_trab01_t9_ssc0903.zip fire_seq.c fire_omp.c Makefile relatorio.pdf

submit2: fire_mpi_omp
	zip entrega_trab02_t9_ssc0903.zip fire_mpi_omp Makefile relatorio.pdf

test: fire_seq fire_omp
	@for f in tests/*.txt entrada_carga_*.txt; do \
		s=$$(./fire_seq $$f 2>&1 | grep -v '^tempo:'); \
		o=$$(./fire_omp $$f 2>&1 | grep -v '^tempo:'); \
		if [ "$$s" = "$$o" ]; then echo "OK    $$f"; else echo "FALHA $$f"; fi; \
	done

relatorio: relatorio.md
	pandoc relatorio.md -f markdown -t pdf -o relatorio.pdf 

fire_seq: fire_seq.c
	$(CC) $(CFLAGS) fire_seq.c -o fire_seq

fire_omp: fire_omp.c
	$(CC) $(CFLAGS) fire_omp.c -o fire_omp

fire_mpi_omp: fire_mpi_omp.c
	mpicc $(CFLAGS) fire_mpi_omp.c -o fire_mpi_omp
