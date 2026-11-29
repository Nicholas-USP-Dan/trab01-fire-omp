CC=gcc
MPICC=mpicc
CFLAGS=-std=c99 -fopenmp -O2

.PHONY: all test test-mpi submit1 submit2 relatorio clean

all: fire_seq fire_omp fire_mpi_omp

# Trabalho 1
submit1: fire_seq fire_omp
	zip entrega_trab01_t9_ssc0903.zip fire_seq.c fire_omp.c Makefile relatorio.pdf

# Trabalho 2: fonte, Makefile e relatório (o relatorio.pdf é o do Overleaf)
submit2:
	zip entrega_trab02_t9_ssc0903.zip fire_mpi_omp.c Makefile relatorio.pdf

test: fire_seq fire_omp
	@for f in tests/*.txt entrada_carga_*.txt; do \
		s=$$(./fire_seq $$f 2>&1 | grep -v '^tempo:'); \
		o=$$(./fire_omp $$f 2>&1 | grep -v '^tempo:'); \
		if [ "$$s" = "$$o" ]; then echo "OK    $$f"; else echo "FALHA $$f"; fi; \
	done

# Compara fire_seq x fire_mpi_omp variando processos (NPS) e threads (TS).
# Ex.: make test-mpi NPS="1 2 4" TS="1 4"
NPS ?= 1 2 3 4 5 8
TS ?= 1 2 4
test-mpi: fire_seq fire_mpi_omp
	NPS="$(NPS)" TS="$(TS)" bash tests/test_mpi.sh

relatorio: relatorio.md
	pandoc relatorio.md -f markdown -t pdf -o relatorio.pdf

fire_seq: fire_seq.c
	$(CC) $(CFLAGS) fire_seq.c -o fire_seq

fire_omp: fire_omp.c
	$(CC) $(CFLAGS) fire_omp.c -o fire_omp

fire_mpi_omp: fire_mpi_omp.c
	$(MPICC) $(CFLAGS) fire_mpi_omp.c -o fire_mpi_omp

clean:
	rm -f fire_seq fire_omp fire_mpi_omp rascunho_mpi
