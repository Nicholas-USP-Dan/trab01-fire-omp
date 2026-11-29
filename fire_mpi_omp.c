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
 *     Cada processo guarda o seu bloco com uma moldura de células fantasmas:
 *     uma linha acima e outra abaixo (recebidas dos vizinhos) e uma coluna
 *     de cada lado (sempre "não combustível"), o que elimina os testes de
 *     limite no cálculo e permite vetorizá-lo. Estado e tempo são guardados
 *     em unsigned char. Os pesos dos 8 vizinhos e o fator
 *     fator_combustivel * (100 - umidade) de cada célula são pré-calculados.
 *   - As células de cada zona de contenção ficam em listas por passo de
 *     ativação, de modo que cada passo só percorre as células que ativa.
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

// Bloco de linhas de um processo, com moldura de células fantasmas.
//
// Todos os vetores do bloco têm (n_linhas + 2) * W posições, com W = C + 2.
// A linha local 0 e a linha n_linhas + 1 são as linhas fantasmas de cima e
// de baixo; a coluna local 0 e a coluna C + 1 são as colunas fantasmas da
// esquerda e da direita. A célula da linha local lr (0 <= lr < n_linhas) e
// coluna c fica, portanto, em (lr + 1) * W + (c + 1).
//
// As linhas fantasmas recebem, a cada passo, as linhas de borda dos processos
// vizinhos; nas bordas da matriz global permanecem como "não combustível".
// As colunas fantasmas nunca são escritas e também permanecem "não
// combustível". Assim, um vizinho fora da matriz nunca contribui para o
// potencial (como exige a especificação) e o cálculo não precisa testar
// limites, o que permite vetorizá-lo.
//
// Estado e tempo usam unsigned char (valores de 0 a 4): 4x menos memória
// lida e escrita por passo do que com int, e mensagens de borda 4x menores.
typedef struct
{
    int n_linhas;      // número de linhas deste processo
    int linha_inicial; // linha global da primeira linha deste processo
    int W;             // largura com as colunas fantasmas: C + 2
    unsigned char *estado_atual;
    unsigned char *proximo_estado;
    unsigned char *tempo_atual;
    unsigned char *proximo_tempo;
    unsigned char *tempo_ignicao; // 2 (veg. rasteira), 4 (floresta) ou 0 (não combustível)
    short *k;                     // fator_combustivel * (100 - umidade), constante na simulação
    // Listas de ativação: as células ativadas no passo p são
    // ativ_celulas[ativ_inicio[p]] .. ativ_celulas[ativ_inicio[p + 1] - 1].
    int *ativ_inicio;  // P + 1 posições
    int *ativ_celulas; // índices (com moldura) das células de alguma zona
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
    free(bloco->estado_atual);
    free(bloco->proximo_estado);
    free(bloco->tempo_atual);
    free(bloco->proximo_tempo);
    free(bloco->tempo_ignicao);
    free(bloco->k);
    free(bloco->ativ_inicio);
    free(bloco->ativ_celulas);

    memset(bloco, 0, sizeof(*bloco));
}

int alocar_bloco(const Configuracao *configuracao, Bloco *bloco)
{
    bloco->W = configuracao->C + 2;
    size_t celulas = (size_t)(bloco->n_linhas + 2) * (size_t)bloco->W;

    // calloc: toda a moldura começa como "não combustível" (0), com tempo 0
    // e k 0, e nunca é escrita pelo cálculo dos passos.
    bloco->estado_atual = calloc(celulas, 1);
    bloco->proximo_estado = calloc(celulas, 1);
    bloco->tempo_atual = calloc(celulas, 1);
    bloco->proximo_tempo = calloc(celulas, 1);
    bloco->tempo_ignicao = calloc(celulas, 1);
    bloco->k = calloc(celulas, sizeof(short));
    bloco->ativ_inicio = calloc((size_t)configuracao->P + 1, sizeof(int));
    bloco->ativ_celulas = NULL;

    if (bloco->estado_atual == NULL || bloco->proximo_estado == NULL ||
        bloco->tempo_atual == NULL || bloco->proximo_tempo == NULL ||
        bloco->tempo_ignicao == NULL || bloco->k == NULL ||
        bloco->ativ_inicio == NULL)
    {
        liberar_bloco(bloco);
        return 0;
    }

    return 1;
}

// Converte as linhas recebidas do raiz (int, sem moldura, n_linhas * C
// posições) para o formato do bloco e monta as listas de ativação.
// Executada antes do trecho cronometrado. Retorna 0 em falha de alocação.
int montar_bloco(const Configuracao *configuracao, Bloco *bloco,
                 const int *cobertura, const int *umidade, const int *ativacao,
                 const int *estado, const int *tempo)
{
    const int C = configuracao->C;
    const int P = configuracao->P;
    const int W = bloco->W;
    int total_ativacoes = 0;

    // Valores por célula. k e tempo_ignicao substituem cobertura e umidade:
    // I = floor(S * fator * (100 - umidade) / 100) = floor(S * k / 100).
    for (int lr = 0; lr < bloco->n_linhas; lr++)
    {
        for (int c = 0; c < C; c++)
        {
            long long i = (long long)lr * C + c;       // sem moldura
            long long b = (long long)(lr + 1) * W + c + 1; // com moldura
            int cob = cobertura[i];

            bloco->estado_atual[b] = (unsigned char)estado[i];
            bloco->tempo_atual[b] = (unsigned char)tempo[i];
            bloco->k[b] = (short)(fator_combustivel[cob] * (100 - umidade[i]));
            bloco->tempo_ignicao[b] = (cob == VEG_RASTEIRA) ? 2 : (cob == FLORESTA) ? 4 : 0;

            // Contagem por passo (ordenação por contagem).
            if (ativacao[i] >= 0)
            {
                bloco->ativ_inicio[ativacao[i] + 1]++;
                total_ativacoes++;
            }
        }
    }

    for (int p = 0; p < P; p++)
        bloco->ativ_inicio[p + 1] += bloco->ativ_inicio[p];

    // O mapa de ativação já guarda o menor passo das zonas sobrepostas, então
    // cada célula aparece em uma única lista: não há escrita concorrente.
    bloco->ativ_celulas = malloc((size_t)(total_ativacoes > 0 ? total_ativacoes : 1) * sizeof(int));
    int *proxima = malloc((size_t)(P > 0 ? P : 1) * sizeof(int));

    if (bloco->ativ_celulas == NULL || proxima == NULL)
    {
        free(proxima);
        return 0;
    }

    for (int p = 0; p < P; p++)
        proxima[p] = bloco->ativ_inicio[p];

    for (int lr = 0; lr < bloco->n_linhas; lr++)
    {
        for (int c = 0; c < C; c++)
        {
            int passo = ativacao[(long long)lr * C + c];
            if (passo >= 0)
                bloco->ativ_celulas[proxima[passo]++] = (lr + 1) * W + c + 1;
        }
    }

    free(proxima);
    return 1;
}

/* ======================================================================
 * Simulação distribuída
 * ====================================================================== */

// Troca das linhas de borda com os vizinhos de cima e de baixo.
// Os dois MPI_Sendrecv são deslocamentos ("shifts") executados por todos os
// processos ao mesmo tempo, então não há serialização em cadeia nem deadlock.
// Nas bordas da matriz o vizinho é MPI_PROC_NULL e nada é transferido, o que
// mantém as linhas fantasmas externas como "não combustível".
// Cada mensagem é uma linha inteira de W bytes, incluindo as colunas
// fantasmas (sempre 0), para que os cantos da moldura também fiquem em 0.
void trocar_bordas(const Bloco *bloco, int acima, int abaixo, MPI_Comm comm)
{
    const int W = bloco->W;
    unsigned char *estado = bloco->estado_atual;

    unsigned char *primeira_linha = estado + W;
    unsigned char *ultima_linha = estado + (long long)bloco->n_linhas * W;
    unsigned char *fantasma_cima = estado;
    unsigned char *fantasma_baixo = estado + (long long)(bloco->n_linhas + 1) * W;

    // Envia a primeira linha para cima; recebe a fantasma de baixo de baixo.
    MPI_Sendrecv(primeira_linha, W, MPI_UNSIGNED_CHAR, acima, 0,
                 fantasma_baixo, W, MPI_UNSIGNED_CHAR, abaixo, 0,
                 comm, MPI_STATUS_IGNORE);

    // Envia a última linha para baixo; recebe a fantasma de cima de cima.
    MPI_Sendrecv(ultima_linha, W, MPI_UNSIGNED_CHAR, abaixo, 1,
                 fantasma_cima, W, MPI_UNSIGNED_CHAR, acima, 1,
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
             int existe_fogo_inicial, int acima, int abaixo, MPI_Comm comm)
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
    const int W = bloco->W;
    const int n_linhas = bloco->n_linhas;
    const int LIMIAR = configuracao->LIMIAR;

    // Peso de cada vizinho de Moore. Depende apenas da posição do vizinho e
    // do vento (constantes), então é calculado uma única vez, aqui.
    int peso[8];
    for (int k = 0; k < 8; k++)
    {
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

        peso[k] = P_v < 1 ? 1 : P_v;
    }

    int continuar = 1;
    long long novas_ignicoes = 0;
    long long chamas_proximo = 0;

    // Uma única região paralela persistente engloba todos os passos.
    // As chamadas MPI são feitas apenas pela thread master (MPI_THREAD_FUNNELED),
    // sempre seguidas de barreira explícita, pois omp master não tem barreira.
#pragma omp parallel num_threads(configuracao->T) default(none) \
    shared(bloco, resultado, continuar, novas_ignicoes, chamas_proximo, peso, \
           C, P, W, n_linhas, LIMIAR, acima, abaixo, comm)
    {
        // Pesos em variáveis privadas
        const int w0 = peso[0], w1 = peso[1], w2 = peso[2], w3 = peso[3];
        const int w4 = peso[4], w5 = peso[5], w6 = peso[6], w7 = peso[7];

        for (int p = 0; p < P && continuar; p++)
        {
            // PASSO 1 — ativação das zonas do passo p.
            // Percorre apenas as células cuja ativação é p (lista montada
            // antes da simulação), em vez de todas as células do bloco.
            // Cada célula aparece uma única vez na lista, então as escritas
            // não se sobrepõem; a barreira implícita do omp for separa a
            // ativação da troca de bordas e da atualização.
            const int ini = bloco->ativ_inicio[p];
            const int fim = bloco->ativ_inicio[p + 1];
            unsigned char *estado_ativ = bloco->estado_atual;
            const int *celulas = bloco->ativ_celulas;

#pragma omp for simd schedule(runtime)
            for (int q = ini; q < fim; q++)
            {
                int i = celulas[q];
                if (estado_ativ[i] == ESTADO_INTACTA)
                    estado_ativ[i] = ESTADO_CONTENCAO;
            }

            // Troca das linhas de borda e zeragem dos acumuladores.
            // A ativação só transforma intactas em contenção, o que não altera
            // o potencial de nenhum vizinho; ainda assim a troca é feita
            // depois dela para que as fantasmas reflitam o estado completo.
#pragma omp master
            {
                trocar_bordas(bloco, acima, abaixo, comm);
                novas_ignicoes = 0;
                chamas_proximo = 0;
            }
#pragma omp barrier

            // PASSO 2 — próximo estado das linhas do processo.
            // omp for distribui as linhas entre as threads e omp simd vetoriza o
            // percurso das colunas. Leituras só em estado_atual/tempo_atual e
            // escritas só em proximo_estado/proximo_tempo, na própria célula.
#pragma omp for schedule(runtime) reduction(+ : novas_ignicoes, chamas_proximo)
            for (int lr = 1; lr <= n_linhas; lr++)
            {
                const long long base = (long long)lr * W;
                const unsigned char *restrict e = bloco->estado_atual + base;
                const unsigned char *restrict t = bloco->tempo_atual + base;
                const unsigned char *restrict g = bloco->tempo_ignicao + base;
                const short *restrict kl = bloco->k + base;
                unsigned char *restrict ne = bloco->proximo_estado + base;
                unsigned char *restrict nt = bloco->proximo_tempo + base;

                int novas_ignicoes_linha = 0;
                int chamas_linha = 0;

#pragma omp simd reduction(+ : novas_ignicoes_linha, chamas_linha)
                for (int c = 1; c <= C; c++)
                {
                    // S = soma dos pesos dos vizinhos de Moore em chamas,
                    // na ordem de dr/dc: NO, N, NE, O, L, SO, S, SE.
                    int S = (e[c - W - 1] == ESTADO_EM_CHAMAS) * w0 +
                            (e[c - W] == ESTADO_EM_CHAMAS) * w1 +
                            (e[c - W + 1] == ESTADO_EM_CHAMAS) * w2 +
                            (e[c - 1] == ESTADO_EM_CHAMAS) * w3 +
                            (e[c + 1] == ESTADO_EM_CHAMAS) * w4 +
                            (e[c + W - 1] == ESTADO_EM_CHAMAS) * w5 +
                            (e[c + W] == ESTADO_EM_CHAMAS) * w6 +
                            (e[c + W + 1] == ESTADO_EM_CHAMAS) * w7;

                    // I = floor(S * fator * (100 - umidade) / 100)
                    int I = (S * kl[c]) / 100;

                    int estado = e[c];
                    int tempo = t[c];
                    int em_chamas = (estado == ESTADO_EM_CHAMAS);

                    // Intacta com I >= LIMIAR entra em chamas; em chamas com
                    // tempo 1 passa a queimada; os demais estados não mudam.
                    int ignicao = (estado == ESTADO_INTACTA) & (I >= LIMIAR);
                    int apaga = em_chamas & (tempo == 1);

                    int proximo = ignicao ? ESTADO_EM_CHAMAS
                                          : (apaga ? ESTADO_QUEIMADA : estado);

                    // Tempo: 2/4 na ignição, tempo - 1 em chamas (0 ao
                    // queimar), 0 nos demais estados.
                    int proximo_t = ignicao ? g[c] : (em_chamas ? tempo - 1 : 0);

                    ne[c] = (unsigned char)proximo;
                    nt[c] = (unsigned char)proximo_t;

                    novas_ignicoes_linha += ignicao;
                    chamas_linha += (proximo == ESTADO_EM_CHAMAS);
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
                unsigned char *temp_estado = bloco->estado_atual;
                bloco->estado_atual = bloco->proximo_estado;
                bloco->proximo_estado = temp_estado;

                unsigned char *temp_tempo = bloco->tempo_atual;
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

    // Buffers temporários (int, sem moldura) para receber as linhas do raiz:
    // cobertura, umidade, ativação, estado e tempo. Os dois últimos são
    // reaproveitados no final para a coleta do estado e do tempo.
    enum { M_COBERTURA, M_UMIDADE, M_ATIVACAO, M_ESTADO, M_TEMPO, N_MATRIZES };
    int *linhas[N_MATRIZES] = {NULL};
    size_t celulas_locais = (size_t)bloco.n_linhas * (size_t)configuracao.C;

    int alocou = alocar_bloco(&configuracao, &bloco);
    for (int m = 0; m < N_MATRIZES; m++)
    {
        linhas[m] = malloc(celulas_locais * sizeof(int));
        if (linhas[m] == NULL)
            alocou = 0;
    }

    int todos_alocaram;
    MPI_Allreduce(&alocou, &todos_alocaram, 1, MPI_INT, MPI_LAND, comm);

    if (!todos_alocaram)
    {
        if (rank == RAIZ)
            fprintf(stderr, "Erro ao alocar memória.\n");

        for (int m = 0; m < N_MATRIZES; m++)
            free(linhas[m]);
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
    // O raiz envia a cada processo as suas linhas de cada matriz; cada
    // processo as converte para o formato do bloco (com moldura, estado e
    // tempo em unsigned char, k e tempo de ignição pré-calculados) e monta as
    // listas de ativação por passo.
    int *matrizes_raiz[N_MATRIZES] = {floresta.cobertura, floresta.umidade, floresta.ativacao,
                                      floresta.estado_atual, floresta.tempo_atual};
    for (int m = 0; m < N_MATRIZES; m++)
        MPI_Scatterv(matrizes_raiz[m], contagens, deslocamentos, tipo_linha,
                     linhas[m], bloco.n_linhas, tipo_linha, RAIZ, comm);

    int montou = montar_bloco(&configuracao, &bloco, linhas[M_COBERTURA], linhas[M_UMIDADE],
                              linhas[M_ATIVACAO], linhas[M_ESTADO], linhas[M_TEMPO]);
    int todos_montaram;
    MPI_Allreduce(&montou, &todos_montaram, 1, MPI_INT, MPI_LAND, comm);

    if (!todos_montaram)
    {
        if (rank == RAIZ)
            fprintf(stderr, "Erro ao alocar memória.\n");

        for (int m = 0; m < N_MATRIZES; m++)
            free(linhas[m]);
        liberar_bloco(&bloco);
        liberar_floresta(&floresta);
        free(contagens);
        free(deslocamentos);
        MPI_Type_free(&tipo_linha);
        MPI_Comm_free(&comm);
        MPI_Finalize();
        return 1;
    }

    free(linhas[M_COBERTURA]);
    free(linhas[M_UMIDADE]);
    free(linhas[M_ATIVACAO]);
    linhas[M_COBERTURA] = linhas[M_UMIDADE] = linhas[M_ATIVACAO] = NULL;

    // ---- Simulação (trecho cronometrado) ---------------------------------
    // A barreira alinha o início em todos os processos; o tempo reportado é
    // o do processo mais lento.
    MPI_Barrier(comm);
    double inicio = omp_get_wtime();

    simular(&configuracao, &bloco, &resultado, existe_fogo_inicial,
            acima, abaixo, comm);

    double tempo_local = omp_get_wtime() - inicio;
    MPI_Reduce(&tempo_local, &resultado.tempo, 1, MPI_DOUBLE, MPI_MAX, RAIZ, comm);

    // ---- Coleta e resultados no raiz (fora do trecho cronometrado) -------
    // Copia as células próprias (sem moldura) de volta para int e as reúne
    // no raiz, na ordem das linhas.
    for (int lr = 0; lr < bloco.n_linhas; lr++)
    {
        for (int c = 0; c < configuracao.C; c++)
        {
            long long i = (long long)lr * configuracao.C + c;
            long long b = (long long)(lr + 1) * bloco.W + c + 1;
            linhas[M_ESTADO][i] = bloco.estado_atual[b];
            linhas[M_TEMPO][i] = bloco.tempo_atual[b];
        }
    }

    MPI_Gatherv(linhas[M_ESTADO], bloco.n_linhas, tipo_linha,
                floresta.estado_atual, contagens, deslocamentos, tipo_linha, RAIZ, comm);
    MPI_Gatherv(linhas[M_TEMPO], bloco.n_linhas, tipo_linha,
                floresta.tempo_atual, contagens, deslocamentos, tipo_linha, RAIZ, comm);

    free(linhas[M_ESTADO]);
    free(linhas[M_TEMPO]);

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
