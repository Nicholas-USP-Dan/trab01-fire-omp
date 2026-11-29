/*
 * SSC0903 - Computação de Alto Desempenho - Trabalho 2 (G09)
 *
 * Simulação paralela da propagação direcional de incêndio com zonas de
 * contenção, em C com MPI + OpenMP.
 *
 * Visão geral (detalhes no relatório, seção PCAM):
 *   - O processo raiz (rank 0) lê e valida a entrada, gera cobertura e
 *     umidade, aplica os focos e constrói o mapa de ativação, exatamente como
 *     na versão sequencial do Trabalho 1 (a geração com rand_r é sequencial).
 *   - A matriz é decomposta em blocos contíguos de linhas, um por processo.
 *     Cada processo guarda, além das suas linhas, uma linha fantasma acima e
 *     outra abaixo nas matrizes de estado (vizinhança de Moore).
 *   - A cada passo: ativação das zonas, troca das linhas de borda com os
 *     vizinhos (MPI_Sendrecv), cálculo do próximo estado (omp for + simd com
 *     reduções), um único MPI_Allreduce com {novas ignições, células em
 *     chamas}, troca dos buffers e teste de parada.
 *   - No final, MPI_Gatherv reúne estado e tempo no raiz, que calcula as
 *     contagens, os percentuais e o checksum, e imprime a saída.
 *
 * Execução: mpirun -np <NPrc> ./fire_mpi_omp <arq_entrada>
 */

#include <stdio.h>
#include <limits.h>
#include <stdlib.h>
#include <stdint.h>
#include <string.h>
#include <mpi.h>
#include <omp.h>

#define RAIZ 0

// cobertura definidos pela especificação
typedef enum
{
    AGUA = 0,
    SOLO_EXPOSTO = 1,
    VEG_RASTEIRA = 2,
    FLORESTA = 3
} Cobertura;

// estado possíveis para células, definidos pela especificação
typedef enum
{
    ESTADO_NAO_COMBUSTIVEL = 0,
    ESTADO_INTACTA = 1,
    ESTADO_EM_CHAMAS = 2,
    ESTADO_QUEIMADA = 3,
    ESTADO_CONTENCAO = 4
} Estado;

// Configuração geral da simulação
typedef struct
{
    int L;             // número de linhas da matriz
    int C;             // número de colunas da matriz
    int P;             // número máximo de passos
    int T;             // número de threads OpenMP por processo
    unsigned int seed; // semente usada por rand_r (só o raiz usa)
    int LIMIAR;        // potencial mínimo para uma nova ignição
    int vento_linha;   // componente vertical da direção do vento
    int vento_coluna;  // componente horizontal da direção do vento
    int V;             // intensidade do vento
} Configuracao;

// Posição de um foco inicial
typedef struct
{
    int linha;
    int coluna;
} Foco;

// Zona retangular de contenção
typedef struct
{
    int passo_ativacao;
    int linha_inicial;
    int coluna_inicial;
    int linha_final;
    int coluna_final;
} Zona;

// Matriz completa (existe apenas no processo raiz).
// Armazenamento linear: indice = linha * C + coluna
typedef struct
{
    int *cobertura;      // cobertura de cada célula
    int *umidade;        // umidade de cada célula
    int *ativacao;       // -1 ou passo de ativação da zona
    int *estado_atual;   // estado no passo atual
    int *proximo_estado; // estado calculado para o próximo passo
    int *tempo_atual;    // tempo de queima no passo atual
    int *proximo_tempo;  // tempo de queima calculado para o próximo passo
} Floresta;

// Bloco de linhas de um processo.
//
// cobertura, umidade, ativacao, tempo_atual e proximo_tempo têm n_linhas * C
// posições: a linha local lr (0 <= lr < n_linhas) começa em lr * C.
//
// estado_atual e proximo_estado têm (n_linhas + 2) * C posições: a linha 0 é
// a linha fantasma de cima, as linhas 1..n_linhas são as linhas do processo e
// a linha n_linhas + 1 é a linha fantasma de baixo. A linha local lr fica,
// portanto, em (lr + 1) * C.
//
// Nas bordas da matriz global as linhas fantasmas permanecem como
// "não combustível" durante toda a simulação, de modo que um vizinho fora da
// matriz nunca contribui para o potencial, como exige a especificação.
typedef struct
{
    int n_linhas;        // número de linhas deste processo
    int linha_inicial;   // linha global da primeira linha deste processo
    long long n_celulas; // n_linhas * C
    int *cobertura;
    int *umidade;
    int *ativacao;
    int *estado_atual;
    int *proximo_estado;
    int *tempo_atual;
    int *proximo_tempo;
} Bloco;

// Resultados calculados durante/depois da simulação.
typedef struct
{
    long long passos;
    long long nao_combustiveis;
    long long intact;
    long long em_chamas;
    long long queimadas;
    long long contencao;
    long long total_ignicoes;
    long long passo_pico;
    long long quantidade_pico;
    double percentual_queimado;
    double percentual_protegido;
    unsigned long long checksum;
    double tempo;
} Resultados;

// Fatores de combustível:
// água = 0, solo exposto = 0, vegetação rasteira = 8, floresta = 12.
const int fator_combustivel[4] = {0, 0, 8, 12};

// Os 8 vizinhos de Moore.
// Cada k representa um deslocamento (dr[k], dc[k]).
const int dr[8] = {-1, -1, -1, 0, 0, 1, 1, 1};
const int dc[8] = {-1, 0, 1, -1, 1, -1, 0, 1};

/* ======================================================================
 * Preparação (somente no processo raiz). Mesmas funções do Trabalho 1, para
 * que a floresta gerada seja idêntica à da versão sequencial.
 * ====================================================================== */

// Converte [linha][coluna] em um índice da matriz linear.
long long indice(const Configuracao *configuracao, int linha, int coluna)
{
    return (long long)linha * configuracao->C + coluna;
}

int ler_configuracao(FILE *arquivo, Configuracao *configuracao)
{
    long long L, C, P, T, seed, LIMIAR;

    if (fscanf(arquivo, "%lld %lld %lld %lld %lld %lld",
               &L, &C, &P, &T, &seed, &LIMIAR) != 6)
        return 0;

    if (L <= 0 || C <= 0 || P < 0 || T <= 0 || LIMIAR <= 0 || seed < 0 ||
        L > INT_MAX || C > INT_MAX || P > INT_MAX || T > INT_MAX ||
        LIMIAR > INT_MAX || seed > UINT_MAX)
        return 0;

    configuracao->L = (int)L;
    configuracao->C = (int)C;
    configuracao->P = (int)P;
    configuracao->T = (int)T;
    configuracao->seed = (unsigned int)seed;
    configuracao->LIMIAR = (int)LIMIAR;

    return 1;
}

int ler_vento(FILE *arquivo, Configuracao *configuracao)
{
    if (fscanf(arquivo, "%d %d %d",
               &configuracao->vento_linha, &configuracao->vento_coluna, &configuracao->V) != 3)
        return 0;

    if (configuracao->vento_linha < -1 || configuracao->vento_linha > 1 ||
        configuracao->vento_coluna < -1 || configuracao->vento_coluna > 1 ||
        (configuracao->vento_linha == 0 && configuracao->vento_coluna == 0) ||
        configuracao->V < 0 || configuracao->V > 5)
        return 0;

    return 1;
}

void liberar_floresta(Floresta *floresta)
{
    free(floresta->cobertura);
    free(floresta->umidade);
    free(floresta->ativacao);
    free(floresta->estado_atual);
    free(floresta->proximo_estado);
    free(floresta->tempo_atual);
    free(floresta->proximo_tempo);

    memset(floresta, 0, sizeof(*floresta));
}

int alocar_floresta(const Configuracao *configuracao, Floresta *floresta)
{
    long long total_celulas = (long long)configuracao->L * configuracao->C;

    floresta->cobertura = malloc((size_t)total_celulas * sizeof(int));
    floresta->umidade = malloc((size_t)total_celulas * sizeof(int));
    floresta->ativacao = malloc((size_t)total_celulas * sizeof(int));

    floresta->estado_atual = malloc((size_t)total_celulas * sizeof(int));
    floresta->proximo_estado = malloc((size_t)total_celulas * sizeof(int));
    floresta->tempo_atual = malloc((size_t)total_celulas * sizeof(int));
    floresta->proximo_tempo = malloc((size_t)total_celulas * sizeof(int));

    if (floresta->cobertura == NULL ||
        floresta->umidade == NULL ||
        floresta->ativacao == NULL ||
        floresta->estado_atual == NULL ||
        floresta->proximo_estado == NULL ||
        floresta->tempo_atual == NULL ||
        floresta->proximo_tempo == NULL)
    {
        liberar_floresta(floresta);
        return 0;
    }

    return 1;
}

int ler_focos_e_zonas(FILE *arquivo, const Configuracao *configuracao, Foco **focos, int *F, Zona **zonas, int *Z)
{
    if (fscanf(arquivo, "%d %d", F, Z) != 2)
        return 0;

    if (*F < 0 || *Z < 0)
        return 0;

    if (*F > 0)
    {
        *focos = malloc((size_t)*F * sizeof(Foco));
        if (*focos == NULL)
            return 0;
    }

    if (*Z > 0)
    {
        *zonas = malloc((size_t)*Z * sizeof(Zona));
        if (*zonas == NULL)
        {
            free(*focos);
            *focos = NULL;
            return 0;
        }
    }

    for (int i = 0; i < *F; i++)
    {
        if (fscanf(arquivo, "%d %d", &(*focos)[i].linha, &(*focos)[i].coluna) != 2)
            return 0;

        if ((*focos)[i].linha < 0 || (*focos)[i].linha >= configuracao->L ||
            (*focos)[i].coluna < 0 || (*focos)[i].coluna >= configuracao->C)
            return 0;

        // Focos repetidos são inválidos
        for (int j = 0; j < i; j++)
        {
            if ((*focos)[j].linha == (*focos)[i].linha &&
                (*focos)[j].coluna == (*focos)[i].coluna)
                return 0;
        }
    }

    for (int i = 0; i < *Z; i++)
    {
        if (fscanf(arquivo, "%d %d %d %d %d",
                   &(*zonas)[i].passo_ativacao,
                   &(*zonas)[i].linha_inicial,
                   &(*zonas)[i].coluna_inicial,
                   &(*zonas)[i].linha_final,
                   &(*zonas)[i].coluna_final) != 5)
            return 0;

        if ((*zonas)[i].passo_ativacao < 0 ||
            (*zonas)[i].passo_ativacao >= configuracao->P)
            return 0;

        if ((*zonas)[i].linha_inicial < 0 ||
            (*zonas)[i].linha_inicial >= configuracao->L ||
            (*zonas)[i].linha_final < 0 ||
            (*zonas)[i].linha_final >= configuracao->L ||
            (*zonas)[i].coluna_inicial < 0 ||
            (*zonas)[i].coluna_inicial >= configuracao->C ||
            (*zonas)[i].coluna_final < 0 ||
            (*zonas)[i].coluna_final >= configuracao->C)
            return 0;

        if ((*zonas)[i].linha_inicial > (*zonas)[i].linha_final ||
            (*zonas)[i].coluna_inicial > (*zonas)[i].coluna_final)
            return 0;
    }

    return 1;
}

int validar_focos_combustiveis(const Configuracao *configuracao,
                               const Floresta *floresta,
                               const Foco *focos, int F)
{
    for (int i = 0; i < F; i++)
    {
        long long indice_celula = indice(configuracao, focos[i].linha, focos[i].coluna);

        if (floresta->cobertura[indice_celula] == AGUA ||
            floresta->cobertura[indice_celula] == SOLO_EXPOSTO)
            return 0;
    }

    return 1;
}

void gerar_cobertura_umidade(Configuracao *configuracao, Floresta *floresta)
{
    long long total_celulas = (long long)configuracao->L * configuracao->C;

    // A geração precisa ser sequencial e seguir a ordem linear linha/coluna
    // Para cada célula: cobertura primeiro, umidade imediatamente depois
    for (long long i = 0; i < total_celulas; i++)
    {
        int valor = rand_r(&configuracao->seed) % 100;

        if (valor < 10)
            floresta->cobertura[i] = AGUA;
        else if (valor < 20)
            floresta->cobertura[i] = SOLO_EXPOSTO;
        else if (valor < 55)
            floresta->cobertura[i] = VEG_RASTEIRA;
        else
            floresta->cobertura[i] = FLORESTA;

        floresta->umidade[i] = rand_r(&configuracao->seed) % 101;
    }
}

void inicializar_estados(const Configuracao *configuracao, Floresta *floresta)
{
    long long total_celulas = (long long)configuracao->L * configuracao->C;

    for (long long i = 0; i < total_celulas; i++)
    {
        if (floresta->cobertura[i] == AGUA ||
            floresta->cobertura[i] == SOLO_EXPOSTO)
            floresta->estado_atual[i] = ESTADO_NAO_COMBUSTIVEL;
        else
            floresta->estado_atual[i] = ESTADO_INTACTA;

        floresta->tempo_atual[i] = 0;
        floresta->proximo_estado[i] = ESTADO_NAO_COMBUSTIVEL;
        floresta->proximo_tempo[i] = 0;
    }
}

int aplicar_focos(const Configuracao *configuracao, Floresta *floresta,
                  const Foco *focos, int F)
{
    if (!validar_focos_combustiveis(configuracao, floresta, focos, F))
        return 0;

    for (int i = 0; i < F; i++)
    {
        long long indice_celula = indice(configuracao, focos[i].linha, focos[i].coluna);

        floresta->estado_atual[indice_celula] = ESTADO_EM_CHAMAS;

        if (floresta->cobertura[indice_celula] == VEG_RASTEIRA)
            floresta->tempo_atual[indice_celula] = 2;
        else
            floresta->tempo_atual[indice_celula] = 4;
    }

    return 1;
}

void construir_mapa_ativacao(const Configuracao *configuracao,
                             Floresta *floresta,
                             const Zona *zonas, int Z)
{
    long long total_celulas = (long long)configuracao->L * configuracao->C;

    for (long long i = 0; i < total_celulas; i++)
        floresta->ativacao[i] = -1;

    for (int z = 0; z < Z; z++)
    {
        for (int linha = zonas[z].linha_inicial; linha <= zonas[z].linha_final; linha++)
        {
            for (int coluna = zonas[z].coluna_inicial;
                 coluna <= zonas[z].coluna_final; coluna++)
            {
                long long indice_celula = indice(configuracao, linha, coluna);

                // Em zonas sobrepostas, guarda o menor passo_ativacao
                if (floresta->ativacao[indice_celula] == -1 ||
                    zonas[z].passo_ativacao < floresta->ativacao[indice_celula])
                    floresta->ativacao[indice_celula] = zonas[z].passo_ativacao;
            }
        }
    }
}

// Lê e prepara toda a floresta no processo raiz.
// Retorna 1 em caso de sucesso; em caso de erro imprime a mesma mensagem da
// versão sequencial e retorna 0.
int preparar_raiz(int argc, char *argv[], Configuracao *configuracao, Floresta *floresta)
{
    if (argc != 2)
    {
        fprintf(stderr, "Uso: mpirun -np <NPrc> ./fire_mpi_omp <arq_entrada>\n");
        return 0;
    }

    FILE *arquivo = fopen(argv[1], "r");

    if (arquivo == NULL)
    {
        perror("Erro ao abrir arquivo de entrada");
        return 0;
    }

    Foco *focos = NULL;
    Zona *zonas = NULL;
    int F = 0; // número de focos iniciais de incêndio
    int Z = 0; // quantidade de zonas de contenção
    int ok = 1;

    if (!ler_configuracao(arquivo, configuracao) ||
        !ler_vento(arquivo, configuracao) ||
        !ler_focos_e_zonas(arquivo, configuracao, &focos, &F, &zonas, &Z))
    {
        fprintf(stderr, "Entrada inválida.\n");
        ok = 0;
    }
    else if (!alocar_floresta(configuracao, floresta))
    {
        fprintf(stderr, "Erro ao alocar memória.\n");
        ok = 0;
    }
    else
    {
        int focos_validos = 1;

        // Duas tarefas independentes (omp task):
        //  (a) geração de cobertura/umidade, estados iniciais e focos, que
        //      precisa ser sequencial por causa de rand_r e da ordem linear;
        //  (b) construção do mapa de ativação, que só depende das zonas.
        // Elas escrevem em vetores disjuntos (a: cobertura, umidade, estado,
        // tempo; b: ativacao), então podem executar ao mesmo tempo.
#pragma omp parallel num_threads(2) default(none) \
    shared(configuracao, floresta, focos, F, zonas, Z, focos_validos)
#pragma omp single
        {
#pragma omp task default(none) shared(configuracao, floresta, focos, F, focos_validos)
            {
                gerar_cobertura_umidade(configuracao, floresta);
                inicializar_estados(configuracao, floresta);
                focos_validos = aplicar_focos(configuracao, floresta, focos, F);
            }

#pragma omp task default(none) shared(configuracao, floresta, zonas, Z)
            construir_mapa_ativacao(configuracao, floresta, zonas, Z);
        }

        if (!focos_validos)
        {
            fprintf(stderr, "Foco inicial sobre célula não combustível.\n");
            liberar_floresta(floresta);
            ok = 0;
        }
    }

    free(focos);
    free(zonas);
    fclose(arquivo);

    return ok;
}

/* ======================================================================
 * Decomposição em blocos de linhas
 * ====================================================================== */

// Divide L linhas entre n processos: as primeiras (L % n) recebem uma linha a
// mais, de modo que a diferença entre dois processos é de no máximo uma linha.
void dividir_linhas(int L, int n, int rank, int *n_linhas, int *linha_inicial)
{
    int base = L / n;
    int resto = L % n;

    *n_linhas = base + (rank < resto ? 1 : 0);
    *linha_inicial = rank * base + (rank < resto ? rank : resto);
}

void liberar_bloco(Bloco *bloco)
{
    free(bloco->cobertura);
    free(bloco->umidade);
    free(bloco->ativacao);
    free(bloco->estado_atual);
    free(bloco->proximo_estado);
    free(bloco->tempo_atual);
    free(bloco->proximo_tempo);

    memset(bloco, 0, sizeof(*bloco));
}

int alocar_bloco(const Configuracao *configuracao, Bloco *bloco)
{
    long long C = configuracao->C;
    size_t celulas = (size_t)bloco->n_celulas;
    size_t celulas_com_fantasmas = (size_t)(bloco->n_linhas + 2) * (size_t)C;

    bloco->cobertura = malloc(celulas * sizeof(int));
    bloco->umidade = malloc(celulas * sizeof(int));
    bloco->ativacao = malloc(celulas * sizeof(int));
    bloco->tempo_atual = malloc(celulas * sizeof(int));
    bloco->proximo_tempo = malloc(celulas * sizeof(int));

    // calloc: as linhas fantasmas começam como "não combustível" (0)
    bloco->estado_atual = calloc(celulas_com_fantasmas, sizeof(int));
    bloco->proximo_estado = calloc(celulas_com_fantasmas, sizeof(int));

    if (bloco->cobertura == NULL || bloco->umidade == NULL ||
        bloco->ativacao == NULL || bloco->tempo_atual == NULL ||
        bloco->proximo_tempo == NULL || bloco->estado_atual == NULL ||
        bloco->proximo_estado == NULL)
    {
        liberar_bloco(bloco);
        return 0;
    }

    return 1;
}

/* ======================================================================
 * Simulação distribuída
 * ====================================================================== */

// Potencial de ignição da célula (linha local lr, coluna) do bloco.
// Os vizinhos de cima/baixo das linhas extremas do bloco são lidos das linhas
// fantasmas, que contêm as linhas dos processos vizinhos (ou "não
// combustível" nas bordas da matriz global).
static inline int calcular_potencial_ignicao(int lr, int coluna,
                                             const Configuracao *configuracao,
                                             const Bloco *bloco)
{
    const int C = configuracao->C;
    int S = 0;

    // Somamos apenas as contribuições dos 8 vizinhos de Moore que estão
    // ESTADO_EM_CHAMAS no estado_atual
    for (int k = 0; k < 8; k++)
    {
        int coluna_vizinho = coluna + dc[k];

        if (coluna_vizinho < 0 || coluna_vizinho >= C)
            continue;

        // +1 por causa da linha fantasma de cima
        long long indice_vizinho = (long long)(lr + 1 + dr[k]) * C + coluna_vizinho;

        if (bloco->estado_atual[indice_vizinho] != ESTADO_EM_CHAMAS)
            continue;

        // Sentido de propagação, do vizinho para a célula avaliada
        int prop_linha = -dr[k];
        int prop_coluna = -dc[k];

        int abs_prop_linha = prop_linha < 0 ? -prop_linha : prop_linha;
        int abs_prop_coluna = prop_coluna < 0 ? -prop_coluna : prop_coluna;

        // Ortogonal = 10; diagonal = 7.
        int P_basico = (abs_prop_linha + abs_prop_coluna == 1) ? 10 : 7;

        // Alinhamento entre a direção de propagação e o vento.
        int A = prop_linha * configuracao->vento_linha + prop_coluna * configuracao->vento_coluna;
        int P_v = P_basico + configuracao->V * A;

        if (P_v < 1)
            P_v = 1;

        S += P_v;
    }

    long long i = (long long)lr * C + coluna;
    int I = (S * fator_combustivel[bloco->cobertura[i]] * (100 - bloco->umidade[i])) / 100;

    return I;
}

// Troca das linhas de borda com os vizinhos de cima e de baixo.
// Os dois MPI_Sendrecv são deslocamentos ("shifts") executados por todos os
// processos ao mesmo tempo, então não há serialização em cadeia nem deadlock.
// Nas bordas da matriz o vizinho é MPI_PROC_NULL e nada é transferido, o que
// mantém as linhas fantasmas externas como "não combustível".
void trocar_bordas(const Bloco *bloco, int C, int acima, int abaixo,
                   MPI_Datatype tipo_linha, MPI_Comm comm)
{
    int *estado = bloco->estado_atual;
    int *primeira_linha = estado + C;
    int *ultima_linha = estado + (long long)bloco->n_linhas * C;
    int *fantasma_cima = estado;
    int *fantasma_baixo = estado + (long long)(bloco->n_linhas + 1) * C;

    // Envia a primeira linha para cima; recebe a fantasma de baixo de baixo.
    MPI_Sendrecv(primeira_linha, 1, tipo_linha, acima, 0,
                 fantasma_baixo, 1, tipo_linha, abaixo, 0,
                 comm, MPI_STATUS_IGNORE);

    // Envia a última linha para baixo; recebe a fantasma de cima de cima.
    MPI_Sendrecv(ultima_linha, 1, tipo_linha, abaixo, 1,
                 fantasma_cima, 1, tipo_linha, acima, 1,
                 comm, MPI_STATUS_IGNORE);
}

// Soma, em todos os processos, {novas ignições, células em chamas} do passo.
// Fica fora da região paralela porque, em algumas implementações de MPI
// (p.ex. Open MPI), MPI_SUM e MPI_LONG_LONG são objetos globais que o
// default(none) exigiria listar.
void reduzir_contadores(const long long locais[2], long long globais[2], MPI_Comm comm)
{
    MPI_Allreduce(locais, globais, 2, MPI_LONG_LONG, MPI_SUM, comm);
}

void simular(const Configuracao *configuracao, Bloco *bloco, Resultados *resultado,
             int existe_fogo_inicial, int acima, int abaixo,
             MPI_Datatype tipo_linha, MPI_Comm comm)
{
    resultado->passos = 0;
    resultado->total_ignicoes = 0;
    resultado->passo_pico = -1;
    resultado->quantidade_pico = 0;

    // Sem células em chamas após os focos iniciais, nenhum passo é executado.
    // O raiz verificou isso e informou a todos no MPI_Bcast da configuração.
    if (!existe_fogo_inicial)
        return;

    const int C = configuracao->C;
    const int P = configuracao->P;
    const int n_linhas = bloco->n_linhas;
    const long long n_celulas = bloco->n_celulas;

    int continuar = 1;
    long long novas_ignicoes = 0;
    long long chamas_proximo = 0;

    // Uma única região paralela persistente engloba todos os passos.
    // As chamadas MPI são feitas apenas pela thread master (MPI_THREAD_FUNNELED),
    // sempre seguidas de barreira explícita, pois omp master não tem barreira.
#pragma omp parallel num_threads(configuracao->T) default(none) \
    shared(configuracao, bloco, resultado, continuar, novas_ignicoes, chamas_proximo, \
           C, P, n_linhas, n_celulas, acima, abaixo, tipo_linha, comm)
    {
        for (int p = 0; p < P && continuar; p++)
        {
            // PASSO 1 — ativação das zonas (somente nas linhas do processo).
            // Cada iteração escreve apenas na própria célula; a barreira
            // implícita do omp for separa a ativação da atualização.
#pragma omp for schedule(runtime)
            for (long long i = 0; i < n_celulas; i++)
            {
                if (bloco->ativacao[i] == p &&
                    bloco->estado_atual[C + i] == ESTADO_INTACTA)
                {
                    bloco->estado_atual[C + i] = ESTADO_CONTENCAO;
                }
            }

            // Troca das linhas de borda e zeragem dos acumuladores.
            // A ativação só transforma intactas em contenção, o que não altera
            // o potencial de nenhum vizinho; ainda assim a troca é feita
            // depois dela para que as fantasmas reflitam o estado completo.
#pragma omp master
            {
                trocar_bordas(bloco, C, acima, abaixo, tipo_linha, comm);
                novas_ignicoes = 0;
                chamas_proximo = 0;
            }
#pragma omp barrier

            // PASSO 2 — próximo estado das linhas do processo.
            // omp for distribui as linhas entre as threads e omp simd vetoriza o
            // percurso das colunas. Leituras só em estado_atual/tempo_atual e
            // escritas só em proximo_estado/proximo_tempo, na própria célula.
#pragma omp for schedule(runtime) reduction(+ : novas_ignicoes, chamas_proximo)
            for (int lr = 0; lr < n_linhas; lr++)
            {
                long long novas_ignicoes_linha = 0;
                long long chamas_linha = 0;

#pragma omp simd reduction(+ : novas_ignicoes_linha, chamas_linha)
                for (int coluna = 0; coluna < C; coluna++)
                {
                    long long i = (long long)lr * C + coluna; // sem fantasmas
                    long long e = i + C;                      // com fantasmas
                    int estado = bloco->estado_atual[e];
                    int proximo = estado;
                    int tempo = 0;

                    if (estado == ESTADO_INTACTA)
                    {
                        int I = calcular_potencial_ignicao(lr, coluna, configuracao, bloco);

                        if (I >= configuracao->LIMIAR)
                        {
                            proximo = ESTADO_EM_CHAMAS;
                            tempo = (bloco->cobertura[i] == VEG_RASTEIRA) ? 2 : 4;
                            novas_ignicoes_linha++;
                        }
                    }
                    else if (estado == ESTADO_EM_CHAMAS)
                    {
                        tempo = bloco->tempo_atual[i] - 1;

                        if (tempo == 0)
                            proximo = ESTADO_QUEIMADA;
                    }
                    // não combustível, queimada e contenção não mudam e têm
                    // tempo 0

                    bloco->proximo_estado[e] = proximo;
                    bloco->proximo_tempo[i] = tempo;

                    if (proximo == ESTADO_EM_CHAMAS)
                        chamas_linha++;
                }

                novas_ignicoes += novas_ignicoes_linha;
                chamas_proximo += chamas_linha;
            }

            // PASSOS 3, 4 e 5 — estatísticas globais, troca dos buffers e
            // condição de parada. Um único MPI_Allreduce soma os dois
            // contadores de todos os processos; como todos recebem o mesmo
            // resultado, todos atualizam o pico e decidem a parada juntos.
#pragma omp master
            {
                long long locais[2] = {novas_ignicoes, chamas_proximo};
                long long globais[2];

                reduzir_contadores(locais, globais, comm);

                resultado->total_ignicoes += globais[0];

                // Empate: prevalece o primeiro passo (comparação estrita).
                if (globais[0] > resultado->quantidade_pico)
                {
                    resultado->quantidade_pico = globais[0];
                    resultado->passo_pico = p;
                }

                // Troca segura dos buffers: apenas permuta de ponteiros.
                int *temp_estado = bloco->estado_atual;
                bloco->estado_atual = bloco->proximo_estado;
                bloco->proximo_estado = temp_estado;

                int *temp_tempo = bloco->tempo_atual;
                bloco->tempo_atual = bloco->proximo_tempo;
                bloco->proximo_tempo = temp_tempo;

                resultado->passos++;
                continuar = (globais[1] > 0);
            }
            // A barreira torna a troca dos ponteiros e o novo valor de
            // continuar visíveis a todas as threads antes do próximo passo.
#pragma omp barrier
        }
    }
}

/* ======================================================================
 * Resultados finais (somente no processo raiz, fora do trecho cronometrado)
 * ====================================================================== */

void calcular_resultados(const Configuracao *configuracao, const Floresta *floresta, Resultados *resultado)
{
    long long total_celulas = (long long)configuracao->L * configuracao->C;
    long long combustiveis_iniciais = 0;

    resultado->nao_combustiveis = 0;
    resultado->intact = 0;
    resultado->em_chamas = 0;
    resultado->queimadas = 0;
    resultado->contencao = 0;

    for (long long i = 0; i < total_celulas; i++)
    {
        switch (floresta->estado_atual[i])
        {
        case ESTADO_NAO_COMBUSTIVEL:
            resultado->nao_combustiveis++;
            break;
        case ESTADO_INTACTA:
            resultado->intact++;
            break;
        case ESTADO_EM_CHAMAS:
            resultado->em_chamas++;
            break;
        case ESTADO_QUEIMADA:
            resultado->queimadas++;
            break;
        case ESTADO_CONTENCAO:
            resultado->contencao++;
            break;
        }

        if (floresta->cobertura[i] == VEG_RASTEIRA ||
            floresta->cobertura[i] == FLORESTA)
            combustiveis_iniciais++;
    }

    if (combustiveis_iniciais == 0)
    {
        resultado->percentual_queimado = 0.0;
        resultado->percentual_protegido = 0.0;
    }
    else
    {
        resultado->percentual_queimado =
            100.0 * (resultado->queimadas + resultado->em_chamas) /
            combustiveis_iniciais;

        resultado->percentual_protegido = 100.0 * resultado->contencao / combustiveis_iniciais;
    }
}

unsigned long long calcular_checksum(const Configuracao *configuracao, const Floresta *floresta)
{
    long long total_celulas = (long long)configuracao->L * configuracao->C;
    unsigned long long checksum = 0;

    // O checksum é sequencial e segue a ordem linear da matriz.
    for (long long i = 0; i < total_celulas; i++)
    {
        checksum = checksum * 31ULL + (unsigned long long)floresta->estado_atual[i];
        checksum = checksum * 31ULL + (unsigned long long)floresta->tempo_atual[i];
    }

    return checksum;
}

void imprimir_resultados(const Resultados *resultado)
{
    printf("passos: %lld\n", resultado->passos);
    printf("nao_combustiveis: %lld\n", resultado->nao_combustiveis);
    printf("intactas: %lld\n", resultado->intact);
    printf("em_chamas: %lld\n", resultado->em_chamas);
    printf("queimadas: %lld\n", resultado->queimadas);
    printf("contencao: %lld\n", resultado->contencao);
    printf("total_ignicoes: %lld\n", resultado->total_ignicoes);
    printf("pico_ignicoes: %lld %lld\n",
           resultado->passo_pico, resultado->quantidade_pico);
    printf("percentual_queimado: %.2f\n", resultado->percentual_queimado);
    printf("percentual_protegido: %.2f\n", resultado->percentual_protegido);
    printf("checksum: %llu\n", resultado->checksum);
    printf("tempo: %.6f\n", resultado->tempo);
}

/* ====================================================================== */

int main(int argc, char *argv[])
{
    int fornecido;
    MPI_Init_thread(&argc, &argv, MPI_THREAD_FUNNELED, &fornecido);

    int rank, nprocs;
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);

    if (rank == RAIZ && fornecido < MPI_THREAD_FUNNELED)
        fprintf(stderr, "Aviso: a biblioteca MPI não garante MPI_THREAD_FUNNELED.\n");

    // Sem OMP_SCHEDULE, o libgomp assume dynamic,1 e serializa os laços.
    // O override pela variável de ambiente continua valendo.
    if (getenv("OMP_SCHEDULE") == NULL)
        omp_set_schedule(omp_sched_static, 0);

    Configuracao configuracao = {0};
    Floresta floresta = {0}; // matriz completa, só no raiz
    Resultados resultado = {0};

    // ---- Preparação no raiz e difusão da configuração -------------------
    // Vetor único para um só MPI_Bcast: flag de entrada válida, parâmetros
    // usados na simulação e se existe fogo após os focos iniciais.
    int parametros[10] = {0};

    if (rank == RAIZ)
    {
        int ok = preparar_raiz(argc, argv, &configuracao, &floresta);
        int existe_fogo = 0;

        if (ok)
        {
            long long total_celulas = (long long)configuracao.L * configuracao.C;

            for (long long i = 0; i < total_celulas && !existe_fogo; i++)
                existe_fogo = (floresta.estado_atual[i] == ESTADO_EM_CHAMAS);
        }

        parametros[0] = ok;
        parametros[1] = configuracao.L;
        parametros[2] = configuracao.C;
        parametros[3] = configuracao.P;
        parametros[4] = configuracao.T;
        parametros[5] = configuracao.LIMIAR;
        parametros[6] = configuracao.vento_linha;
        parametros[7] = configuracao.vento_coluna;
        parametros[8] = configuracao.V;
        parametros[9] = existe_fogo;
    }

    MPI_Bcast(parametros, 10, MPI_INT, RAIZ, MPI_COMM_WORLD);

    if (!parametros[0])
    {
        // Entrada inválida: o raiz já imprimiu a mensagem; todos encerram.
        MPI_Finalize();
        return 1;
    }

    configuracao.L = parametros[1];
    configuracao.C = parametros[2];
    configuracao.P = parametros[3];
    configuracao.T = parametros[4];
    configuracao.LIMIAR = parametros[5];
    configuracao.vento_linha = parametros[6];
    configuracao.vento_coluna = parametros[7];
    configuracao.V = parametros[8];
    int existe_fogo_inicial = parametros[9];

    // ---- Decomposição -----------------------------------------------------
    // Se houver mais processos do que linhas, apenas os L primeiros recebem
    // linhas. Os demais saem de um subcomunicador e não participam.
    int n_ativos = nprocs < configuracao.L ? nprocs : configuracao.L;
    MPI_Comm comm;
    MPI_Comm_split(MPI_COMM_WORLD, rank < n_ativos ? 0 : MPI_UNDEFINED, rank, &comm);

    if (comm == MPI_COMM_NULL)
    {
        MPI_Finalize();
        return 0;
    }

    // Uma linha da matriz como tipo MPI: contagens e deslocamentos passam a
    // ser em linhas, o que evita estouro de int em matrizes grandes.
    MPI_Datatype tipo_linha;
    MPI_Type_contiguous(configuracao.C, MPI_INT, &tipo_linha);
    MPI_Type_commit(&tipo_linha);

    int *contagens = malloc((size_t)n_ativos * sizeof(int));
    int *deslocamentos = malloc((size_t)n_ativos * sizeof(int));

    for (int r = 0; r < n_ativos; r++)
        dividir_linhas(configuracao.L, n_ativos, r, &contagens[r], &deslocamentos[r]);

    Bloco bloco = {0};
    bloco.n_linhas = contagens[rank];
    bloco.linha_inicial = deslocamentos[rank];
    bloco.n_celulas = (long long)bloco.n_linhas * configuracao.C;

    int alocou = alocar_bloco(&configuracao, &bloco);
    int todos_alocaram;
    MPI_Allreduce(&alocou, &todos_alocaram, 1, MPI_INT, MPI_LAND, comm);

    if (!todos_alocaram)
    {
        if (rank == RAIZ)
            fprintf(stderr, "Erro ao alocar memória.\n");

        liberar_bloco(&bloco);
        liberar_floresta(&floresta);
        free(contagens);
        free(deslocamentos);
        MPI_Type_free(&tipo_linha);
        MPI_Comm_free(&comm);
        MPI_Finalize();
        return 1;
    }

    int acima = (rank > 0) ? rank - 1 : MPI_PROC_NULL;
    int abaixo = (rank < n_ativos - 1) ? rank + 1 : MPI_PROC_NULL;

    // ---- Distribuição das matrizes ---------------------------------------
    // O estado é recebido a partir da segunda linha local (após a fantasma).
    MPI_Scatterv(floresta.cobertura, contagens, deslocamentos, tipo_linha,
                 bloco.cobertura, bloco.n_linhas, tipo_linha, RAIZ, comm);
    MPI_Scatterv(floresta.umidade, contagens, deslocamentos, tipo_linha,
                 bloco.umidade, bloco.n_linhas, tipo_linha, RAIZ, comm);
    MPI_Scatterv(floresta.ativacao, contagens, deslocamentos, tipo_linha,
                 bloco.ativacao, bloco.n_linhas, tipo_linha, RAIZ, comm);
    MPI_Scatterv(floresta.estado_atual, contagens, deslocamentos, tipo_linha,
                 bloco.estado_atual + configuracao.C, bloco.n_linhas, tipo_linha, RAIZ, comm);
    MPI_Scatterv(floresta.tempo_atual, contagens, deslocamentos, tipo_linha,
                 bloco.tempo_atual, bloco.n_linhas, tipo_linha, RAIZ, comm);

    // ---- Simulação (trecho cronometrado) ---------------------------------
    // A barreira alinha o início em todos os processos; o tempo reportado é
    // o do processo mais lento.
    MPI_Barrier(comm);
    double inicio = omp_get_wtime();

    simular(&configuracao, &bloco, &resultado, existe_fogo_inicial,
            acima, abaixo, tipo_linha, comm);

    double tempo_local = omp_get_wtime() - inicio;
    MPI_Reduce(&tempo_local, &resultado.tempo, 1, MPI_DOUBLE, MPI_MAX, RAIZ, comm);

    // ---- Coleta e resultados no raiz (fora do trecho cronometrado) -------
    MPI_Gatherv(bloco.estado_atual + configuracao.C, bloco.n_linhas, tipo_linha,
                floresta.estado_atual, contagens, deslocamentos, tipo_linha, RAIZ, comm);
    MPI_Gatherv(bloco.tempo_atual, bloco.n_linhas, tipo_linha,
                floresta.tempo_atual, contagens, deslocamentos, tipo_linha, RAIZ, comm);

    if (rank == RAIZ)
    {
        // Contagens/percentuais e checksum são independentes: duas tarefas.
        // O checksum continua sequencial e na ordem linear dentro da sua
        // tarefa; as tarefas escrevem campos distintos de resultado.
        Resultados *r = &resultado;
        const Configuracao *cfg = &configuracao;
        const Floresta *fl = &floresta;

#pragma omp parallel num_threads(2) default(none) shared(r, cfg, fl)
#pragma omp single
        {
#pragma omp task default(none) shared(r, cfg, fl)
            calcular_resultados(cfg, fl, r);

#pragma omp task default(none) shared(r, cfg, fl)
            r->checksum = calcular_checksum(cfg, fl);
        }

        imprimir_resultados(&resultado);
        liberar_floresta(&floresta);
    }

    liberar_bloco(&bloco);
    free(contagens);
    free(deslocamentos);
    MPI_Type_free(&tipo_linha);
    MPI_Comm_free(&comm);
    MPI_Finalize();

    return 0;
}
