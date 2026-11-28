#include <mpi.h>
#include <stddef.h>
#include <stdio.h>
#include <stdlib.h>

#define _CONFIG_COUNT 8

// NOTA: Removi o seed pois nao preciso dele para a comunicacao
typedef struct
{
    int L;             // número de linhas da matriz
    int C;             // número de colunas da matriz
    int P;             // número máximo de passos
    int T;             // número de threads da versão OpenMP
    int LIMIAR;        // potencial mínimo para uma nova ignição
    int vento_linha;   // componente vertical da direção do vento
    int vento_coluna;  // componente horizontal da direção do vento
    int V;             // intensidade do vento
} Configuracao;

const int _config_blocklengths[_CONFIG_COUNT] = {1, 1, 1, 1, 1, 1, 1, 1};
const MPI_Datatype _config_types[_CONFIG_COUNT] = {MPI_INT, MPI_INT, MPI_INT, MPI_INT,
                                    MPI_INT, MPI_INT, MPI_INT, MPI_INT};
const MPI_Aint _config_offsets[_CONFIG_COUNT] = {
    offsetof(Configuracao, L),
    offsetof(Configuracao, C),
    offsetof(Configuracao, P),
    offsetof(Configuracao, T),
    offsetof(Configuracao, LIMIAR),
    offsetof(Configuracao, vento_linha),
    offsetof(Configuracao, vento_coluna),
    offsetof(Configuracao, V),
};

// NOTA: Estou removendo proximo_estado e proximo_tempo pois so existem na simulacao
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

void liberar_floresta(Floresta *const floresta)
{
    free(floresta->cobertura);
    free(floresta->umidade);
    free(floresta->ativacao);
    free(floresta->estado_atual);
    free(floresta->tempo_atual);
}

void gen_matrizes(Configuracao *const config, Floresta *const floresta)
{
    for (int i = 0; i < config->L * config->C; i++)
    {
        floresta->estado_atual[i] = i;
        floresta->cobertura[i] = i % 4;
        floresta->umidade[i] = (i + 50) % 100;
        floresta->ativacao[i] = i % 2;
        floresta->tempo_atual[i] = i % 5;
    }
}

struct stats_passo
{
    long long novas_ignicoes;
    long long chamas_proximo;
};

// NOTA: Tomei a seguinte diretiva - todas as comunicacoes MPI devem ser
// realizadas na main. Assim eu tive que achatar a funcao simular para que
// eu a chame passo a passo
void simular(const int rank, const int estado_alloc_size, Configuracao *const config, Floresta *const floresta, struct stats_passo *const out_res)
{
    if (rank == 2)
        out_res->chamas_proximo = 1;
    else
        out_res->chamas_proximo = 0;

    if (rank % 3 == 0)
        out_res->novas_ignicoes = 10;
    else
        out_res->novas_ignicoes = 0;

    int offset = (rank == 0) ? 0 : config->C;
    for (int i = 0; i < estado_alloc_size; i++)
    {
        floresta->proximo_estado[offset + i] = floresta->estado_atual[offset + i] + 1;
    }

    int *_tmp_pointer = floresta->estado_atual;
    floresta->estado_atual = floresta->proximo_estado;
    floresta->proximo_estado = _tmp_pointer;
}

// TODO: Transferir as passagens de matrizes para a struct Floresta
// QUESTAO: Passo toda a struct ou passo array por array? Como no codigo
// estamos gerando matriz por matriz talvez valha a pena...
int main(int argc, char *argv[])
{
    // === Variaveis iguais por todos os processos
    int nprocs, root = 0;
    int *counts_estado, *displs_estado;
    int *counts_static, *displs_const;
    long long linhas_per_proc;

    MPI_Datatype mpi_tipo_config;

    Configuracao config;

    // === Variaveis por processo (conhecidas somente pelo processo executando)
    int my_rank;

    Floresta my_floresta;

    struct stats_passo my_res;

    // === Variaveis alocadas/conhecidas somente no root
    Floresta root_floresta;

    long long root_passo_pico = -1;
    long long root_quantidade_pico = 0;


    // === Comeco do MPI ===
    MPI_Init(&argc, &argv);
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs);
    MPI_Comm_rank(MPI_COMM_WORLD, &my_rank);

    // === Declaracao do tipo do config ===
    MPI_Type_create_struct(_CONFIG_COUNT, _config_blocklengths, _config_offsets, _config_types, &mpi_tipo_config);
    MPI_Type_commit(&mpi_tipo_config);
    
    if (my_rank == root)
    {
        int _l, _c;

        // === Ler a configuracao inicial
        if (argc != 2)
        {
            printf("Inserir as linhas e colunas...\n");
            exit(1);
            MPI_Abort(MPI_COMM_WORLD, 1);
        }

        sscanf(argv[1], "%d,%d", &_l, &_c);

        // Resto da leitura...
        config = (Configuracao){
            .L = _l,
            .C = _c,
            .P = 10,
            .T = 4,
            .LIMIAR = 100,
            .vento_linha = 1,
            .vento_coluna = 0,
            .V = 10
        };
    }

    MPI_Bcast(&config, 1, mpi_tipo_config, root, MPI_COMM_WORLD);

    // if (my_rank == 1)
    // {
    //     printf("[proc 1] L = %d, C = %d\n", my_conf.L, my_conf.C);
    // }
    
    linhas_per_proc = config.L / nprocs;

    counts_estado = (int *)malloc(nprocs * sizeof(int));
    displs_estado = (int *)malloc(nprocs * sizeof(int));
    counts_static  = (int *)malloc(nprocs * sizeof(int));
    displs_const  = (int *)malloc(nprocs * sizeof(int));
    
    for (int i = 0; i < nprocs; i++)
    {
        counts_static[i] = i == nprocs - 1 ? (linhas_per_proc + config.L % nprocs) * config.C
                                           : linhas_per_proc * config.C;
        displs_const[i] = linhas_per_proc * i * config.C;
    }

    for (int i = 0; i < nprocs; i++)
    {
        counts_estado[i] = (i == 0 || i == nprocs - 1)
                           ? counts_static[i] + config.C
                           : counts_static[i] + 2 * config.C;

        displs_estado[i] = i == 0 ? displs_const[i] : displs_const[i] - config.C;
    }

    my_floresta.cobertura    = (int *)malloc(counts_static[my_rank] * sizeof(int));
    my_floresta.umidade      = (int *)malloc(counts_static[my_rank] * sizeof(int));
    my_floresta.ativacao     = (int *)malloc(counts_static[my_rank] * sizeof(int));
    my_floresta.estado_atual = (int *)malloc(counts_estado[my_rank] * sizeof(int));
    my_floresta.proximo_estado = (int *)malloc(counts_estado[my_rank] * sizeof(int));
    my_floresta.tempo_atual  = (int *)malloc(counts_static[my_rank] * sizeof(int));
    my_floresta.proximo_tempo  = (int *)malloc(counts_static[my_rank] * sizeof(int));

    if (my_rank == root)
    {
        // Geracao das matrizes iniciais

        root_floresta.cobertura = (int *)malloc(config.L * config.C * sizeof(int));
        root_floresta.umidade = (int *)malloc(config.L * config.C * sizeof(int));
        root_floresta.ativacao = (int *)malloc(config.L * config.C * sizeof(int));
        root_floresta.estado_atual = (int *)malloc(config.L * config.C * sizeof(int));
        root_floresta.tempo_atual = (int *)malloc(config.L * config.C * sizeof(int));

        gen_matrizes(&config, &root_floresta);

        // for (int i = 0; i < nprocs; i++)
        // {
        //     printf("counts[%d] = %d\n", i, counts_estado[i]);
        //     printf("displs[%d] = %d\n", i, displs_estado[i]);
        // }
    }

    // Usar non-blocking? Acho que nao vale a pena, ja que nao ha nada a fazer no meio
    //
    // Eu poderia ir gerando as matrizes um por um e ir as compartilhando quando terminassem
    MPI_Scatterv(root_floresta.cobertura, counts_static, displs_const, MPI_INT, my_floresta.cobertura, counts_static[my_rank], MPI_INT, root, MPI_COMM_WORLD);
    MPI_Scatterv(root_floresta.umidade, counts_static, displs_const, MPI_INT, my_floresta.umidade, counts_static[my_rank], MPI_INT, root, MPI_COMM_WORLD);
    MPI_Scatterv(root_floresta.ativacao, counts_static, displs_const, MPI_INT, my_floresta.ativacao, counts_static[my_rank], MPI_INT, root, MPI_COMM_WORLD);
    MPI_Scatterv(root_floresta.estado_atual, counts_estado, displs_estado, MPI_INT, my_floresta.estado_atual, counts_estado[my_rank], MPI_INT, root, MPI_COMM_WORLD);
    MPI_Scatterv(root_floresta.tempo_atual, counts_static, displs_const, MPI_INT, my_floresta.tempo_atual, counts_static[my_rank], MPI_INT, root, MPI_COMM_WORLD);
    
    // for (int i = 0; i < counts_const[my_rank]; i++)
    // {
    //     printf("[proc %d] my_cobertura[%d], my_umidade[%d] = %d, %d\n", my_rank, i, i, my_floresta.cobertura[i], my_floresta.umidade[i]);
    // }

    // === Fazer computacao ===
    for (int p = 0; p < config.P; p++)
    {
        if (p > 0)
        {
            long long _displ_recv, _displ_send;
            int _tag_recv, _tag_send;

            // Compartilhar linha com o processo acima
            if (my_rank > 0)
            {
                _displ_recv  = 0;
                _displ_send = config.C;

                _tag_recv = my_rank - 1;
                _tag_send = my_rank;

                // MPI_Sendrecv(const void *sendbuf, int sendcount, MPI_Datatype sendtype, int dest, int sendtag, void *recvbuf, int recvcount, MPI_Datatype recvtype, int source, int recvtag, MPI_Comm comm, MPI_Status *status)
                MPI_Sendrecv(my_floresta.estado_atual + _displ_send, config.C, MPI_INT, my_rank - 1, _tag_send, my_floresta.estado_atual + _displ_recv, config.C, MPI_INT, my_rank - 1, _tag_recv, MPI_COMM_WORLD, MPI_STATUS_IGNORE);

                // Debug dos displacements
                // printf("[%d, proc %d, UP] displ_in_real = %lld, displ_out_real = %lld\n", p, my_rank, displ_linha_in + displs_estado[my_rank], displ_linha_out + displs_estado[my_rank]);
            }

            // Compartilhar linha com o processo abaixo
            if (my_rank < nprocs - 1)
            {
                _displ_recv = counts_estado[my_rank] - config.C;
                _displ_send = counts_estado[my_rank] - 2 * config.C;

                _tag_recv = my_rank + 1;
                _tag_send = my_rank;

                // MPI_Sendrecv(const void *sendbuf, int sendcount, MPI_Datatype sendtype, int dest, int sendtag, void *recvbuf, int recvcount, MPI_Datatype recvtype, int source, int recvtag, MPI_Comm comm, MPI_Status *status)
                MPI_Sendrecv(my_floresta.estado_atual + _displ_send, config.C, MPI_INT, my_rank + 1, _tag_send, my_floresta.estado_atual + _displ_recv, config.C, MPI_INT, my_rank + 1, _tag_recv, MPI_COMM_WORLD, MPI_STATUS_IGNORE);
                
                // Debug dos displacements
                // printf("[%d, proc %d, DOWN] displ_in_real = %lld, displ_out_real = %lld\n", p, my_rank, displ_linha_in + displs_estado[my_rank], displ_linha_out + displs_estado[my_rank]);
            }
        }

        // if (my_rank == 1)
        // {
        //     for (int i = 0; i < counts_estado[my_rank]; i++)
        //     {
        //         printf("%d ", my_floresta.estado_atual[i]);
        //         if ((i+1) % config.C == 0) printf("\n");
        //     }

        //     printf("\n");
        // }

        simular(my_rank, counts_static[my_rank], &config, &my_floresta, &my_res);

        int my_continuar = my_res.chamas_proximo > 0;
        int all_continuar;

        long long _all_novas_ignicoes;

        // Calculo do pico
        // Use non-blocking, pois so preciso desse resultado no proximo calculo ou
        // na hora de gerar as estatisticas
        MPI_Reduce(&my_res.novas_ignicoes, &_all_novas_ignicoes, 1, MPI_LONG_LONG, MPI_SUM, root, MPI_COMM_WORLD);

        if (my_rank == root)
        {
            if (_all_novas_ignicoes > root_quantidade_pico)
            {
                root_quantidade_pico = _all_novas_ignicoes;
                root_passo_pico = p;
            }
        }
        
        MPI_Allreduce(&my_continuar, &all_continuar, 1, MPI_INT, MPI_LOR, MPI_COMM_WORLD);

        // if (my_rank == 1) printf("[%d] continuar_reduce: %d\n", p, all_continuar);

        if (!all_continuar)
        {
            if (my_rank == 1) printf("Quebrou...\n");
            break;
        }
    }
    
    if (my_rank == root)
    {
        printf("pico: passo = %lld, ignicoes = %lld\n", root_passo_pico, root_quantidade_pico);
    }
    
    MPI_Type_free(&mpi_tipo_config);
    
    // === Free de var. globais
    free(counts_estado);
    free(displs_estado);

    // === Free de var. locais
    free(my_floresta.cobertura);
    free(my_floresta.umidade);
    free(my_floresta.ativacao);
    free(my_floresta.estado_atual);
    free(my_floresta.proximo_estado);
    free(my_floresta.tempo_atual);
    free(my_floresta.proximo_tempo);
    
    // === Free de var. do root
    if (my_rank == root)
    {
        free(root_floresta.cobertura);
        free(root_floresta.umidade);
        free(root_floresta.ativacao);
        free(root_floresta.estado_atual);
        free(root_floresta.tempo_atual);
    }

    MPI_Finalize();

    return 0;
}
