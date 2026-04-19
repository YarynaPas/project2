
#define _CRT_SECURE_NO_WARNINGS
#define _USE_MATH_DEFINES 
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <time.h>
#include <string.h>
#include <mpi.h>

 /* Константи*/
#define MAX_FILENAME 256
#define OUTPUT_FILE  "results.txt"
#define INPUT_FILE   "input.txt"

    /*  Тип функції для інтегрування*/
typedef double (*IntegrandFn)(double);

/* 
   ПІДІНТЕГРАЛЬНІ ФУНКЦІЇ
    */

   /* Функція 1: sin(x) — аналітичний результат: -cos(b)+cos(a) */
double fn_sin(double x) { return sin(x); }

/* Функція 2: x^2 — аналітичний результат: (b^3-a^3)/3 */
double fn_square(double x) { return x * x; }

/* Функція 3: e^x — аналітичний результат: e^b - e^a */
double fn_exp(double x) { return exp(x); }

/* Функція 4: 1/(1+x^2) — аналітичний результат: arctan(b)-arctan(a) */
double fn_atan_deriv(double x) { return 1.0 / (1.0 + x * x); }

/* Таблиця функцій для вибору */
IntegrandFn fn_table[] = { fn_sin, fn_square, fn_exp, fn_atan_deriv };
const char* fn_names[] = { "sin(x)", "x^2", "exp(x)", "1/(1+x^2)" };
int fn_count = 4;

/* 
   АНАЛІТИЧНІ ВІДПОВІДІ (для перевірки)
   */
double analytical(int fn_id, double a, double b)
{
    switch (fn_id) {
    case 0: return -cos(b) + cos(a);           /* sin(x) */
    case 1: return (b * b * b - a * a * a) / 3.0;      /* x^2    */
    case 2: return exp(b) - exp(a);             /* e^x    */
    case 3: return atan(b) - atan(a);           /* 1/(1+x^2) */
    default: return 0.0;
    }
}

/* 
   ЛОКАЛЬНЕ ІНТЕГРУВАННЯ — метод трапецій
   Інтегрує f на відрізку [lo, hi] з n кроків
    */
double local_trapezoid(IntegrandFn f, double lo, double hi, long n)
{
    double h = (hi - lo) / (double)n;  /* крок */
    double sum = 0.5 * (f(lo) + f(hi));  /* крайні точки */
    long i;
    for (i = 1; i < n; i++)
        sum += f(lo + i * h);
    return sum * h;
}

/* 
   ЛОКАЛЬНЕ ІНТЕГРУВАННЯ — метод Сімпсона
   n має бути парним; якщо непарне — збільшується на 1
    */
double local_simpson(IntegrandFn f, double lo, double hi, long n)
{
    if (n % 2 != 0) n++;          /* Сімпсон вимагає парне n */
    double h = (hi - lo) / (double)n;
    double sum = f(lo) + f(hi);   /* перша і остання точки */
    long i;
    for (i = 1; i < n; i++) {
        double x = lo + i * h;
        sum += (i % 2 == 0) ? 2.0 * f(x) : 4.0 * f(x);
    }
    return sum * h / 3.0;
}

/* 
   ЗЧИТУВАННЯ ПАРАМЕТРІВ З ФАЙЛУ (режим 0)
   Формат input.txt:
     a b n fn_id
 */
int read_from_file(double* a, double* b, long* n, int* fn_id)
{
    FILE* fp = fopen(INPUT_FILE, "r");
    if (!fp) {
        fprintf(stderr, "[ERROR] Cannot open '%s'\n", INPUT_FILE);
        return 0;
    }
    if (fscanf(fp, "%lf %lf %ld %d", a, b, n, fn_id) != 4) {
        fprintf(stderr, "[ERROR] Invalid format in '%s'\n", INPUT_FILE);
        fclose(fp);
        return 0;
    }
    fclose(fp);
    return 1;
}

/* 
   ГЕНЕРАЦІЯ ВИПАДКОВИХ ПАРАМЕТРІВ (режим 1)
   */
void random_params(double* a, double* b, long* n, int* fn_id)
{
    srand((unsigned)time(NULL));
    *a = (double)(rand() % 10);          /* [0, 9]  */
    *b = *a + 1.0 + (double)(rand() % 9);/* > a     */
    *n = 100000 + (long)(rand() % 900000);/* 100K–1M */
    *fn_id = rand() % fn_count;
}

/* 
   ФІКСОВАНА ТЕСТОВА ФУНКЦІЯ (режим 2)
   Інтеграл sin(x) від 0 до π ≈ 2.0
    */
void preset_params(double* a, double* b, long* n, int* fn_id)
{
    *a = 0.0;
    *b = M_PI;
    *n = 1000000;   /* 1 мільйон кроків */
    *fn_id = 0;         /* sin(x)            */
}

/* 
   ЗАПИС РЕЗУЛЬТАТІВ У ФАЙЛ
  */
void write_results(const char* path,
    double a, double b, long n, int fn_id,
    double trap_result, double simp_result,
    double exact, int nprocs,
    double trap_time, double simp_time,
    double seq_trap_time, double seq_simp_time)
{
    FILE* fp = fopen(path, "w");
    if (!fp) { fprintf(stderr, "[ERROR] Cannot write to '%s'\n", path); return; }

    fprintf(fp, "=== MPI Parallel Numerical Integration Results ===\n\n");
    fprintf(fp, "Function  : %s\n", fn_names[fn_id]);
    fprintf(fp, "Interval  : [%.6f, %.6f]\n", a, b);
    fprintf(fp, "Steps (n) : %ld\n", n);
    fprintf(fp, "Processes : %d\n\n", nprocs);

    fprintf(fp, "--- Results ---\n");
    fprintf(fp, "Trapezoid (parallel) : %.15f  (error: %.2e)\n",
        trap_result, fabs(trap_result - exact));
    fprintf(fp, "Simpson   (parallel) : %.15f  (error: %.2e)\n",
        simp_result, fabs(simp_result - exact));
    fprintf(fp, "Analytical           : %.15f\n\n", exact);

    fprintf(fp, "--- Timing ---\n");
    fprintf(fp, "Trapezoid parallel  : %.6f s\n", trap_time);
    fprintf(fp, "Trapezoid sequential: %.6f s\n", seq_trap_time);
    fprintf(fp, "Simpson   parallel  : %.6f s\n", simp_time);
    fprintf(fp, "Simpson   sequential: %.6f s\n", seq_simp_time);
    fprintf(fp, "Speedup (trapezoid) : %.3fx\n", seq_trap_time / (trap_time > 0 ? trap_time : 1e-9));
    fprintf(fp, "Speedup (simpson)   : %.3fx\n", seq_simp_time / (simp_time > 0 ? simp_time : 1e-9));

    fclose(fp);
    printf("[INFO] Results written to '%s'\n", path);
}

/* 
   ГОЛОВНА ФУНКЦІЯ
   */
int main(int argc, char* argv[])
{
    int rank, nprocs;

    /* ── Ініціалізація MPI ── */
    MPI_Init(&argc, &argv);
    MPI_Comm_rank(MPI_COMM_WORLD, &rank);   /* ранг поточного процесу */
    MPI_Comm_size(MPI_COMM_WORLD, &nprocs); /* загальна кількість процесів */

    /* 
       КРОК 1. Вибір режиму введення (лише процес 0 читає)
       */
    int mode = 2;   /* за замовчуванням: вбудована тестова функція */
    if (argc >= 2) mode = atoi(argv[1]);

    double a, b;    /* межі інтегрування */
    long   n;       /* кількість кроків */
    int    fn_id;   /* ідентифікатор функції */

    if (rank == 0) {
        /* Тільки кореневий процес визначає параметри */
        if (mode == 0) {
            printf("[MODE] Manual input from file '%s'\n", INPUT_FILE);
            if (!read_from_file(&a, &b, &n, &fn_id)) {
                MPI_Abort(MPI_COMM_WORLD, 1);
            }
        }
        else if (mode == 1) {
            printf("[MODE] Random parameter generation\n");
            random_params(&a, &b, &n, &fn_id);
        }
        else {
            printf("[MODE] Preset test function (sin(x) on [0, pi])\n");
            preset_params(&a, &b, &n, &fn_id);
        }
        printf("[PARAMS] f(x)=%s, a=%.4f, b=%.4f, n=%ld, procs=%d\n",
            fn_names[fn_id], a, b, n, nprocs);
    }

    /* 
       КРОК 2. Широкомовна розсилка параметрів усім процесам
       MPI_Bcast — колективна операція
       */
    MPI_Bcast(&a, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&b, 1, MPI_DOUBLE, 0, MPI_COMM_WORLD);
    MPI_Bcast(&n, 1, MPI_LONG, 0, MPI_COMM_WORLD);
    MPI_Bcast(&fn_id, 1, MPI_INT, 0, MPI_COMM_WORLD);

       /* Отримати базову групу з MPI_COMM_WORLD */
    MPI_Group world_group;
    MPI_Comm_group(MPI_COMM_WORLD, &world_group);

    /* Формуємо масиви рангів для кожної групи */
    int* ranks_A = (int*)malloc(nprocs * sizeof(int));
    int* ranks_B = (int*)malloc(nprocs * sizeof(int));
    int cnt_A = 0, cnt_B = 0;

    for (int i = 0; i < nprocs; i++) {
        if (i % 2 == 0) ranks_A[cnt_A++] = i;  /* парні → трапеції */
        else             ranks_B[cnt_B++] = i;  /* непарні → Сімпсон */
    }
    /* Якщо немає непарних (1 процес) — додаємо процес 0 до B теж */
    if (cnt_B == 0) { ranks_B[cnt_B++] = 0; }

    /* Створення нових груп з вибраних рангів */
    MPI_Group group_A, group_B;
    MPI_Group_incl(world_group, cnt_A, ranks_A, &group_A);
    MPI_Group_incl(world_group, cnt_B, ranks_B, &group_B);

    /* Створення нових комунікаторів для кожної групи */
    MPI_Comm comm_A, comm_B;
    MPI_Comm_create(MPI_COMM_WORLD, group_A, &comm_A);
    MPI_Comm_create(MPI_COMM_WORLD, group_B, &comm_B);

    /*
     * Альтернативно: MPI_Comm_split — ділить COMM_WORLD за «кольором»
     * Колір 0 → трапеції, колір 1 → Сімпсон
     */
    int color_split = (rank % 2 == 0) ? 0 : 1;
    MPI_Comm comm_split;
    MPI_Comm_split(MPI_COMM_WORLD, color_split, rank, &comm_split);

    /* Ранг і розмір у власному комунікаторі */
    int split_rank, split_size;
    MPI_Comm_rank(comm_split, &split_rank);
    MPI_Comm_size(comm_split, &split_size);

    free(ranks_A);
    free(ranks_B);

    /* ─────────────────────────────────────────────────────
       КРОК 4. Розподіл відрізка між процесами
       Кожен процес отримує підвідрізок [local_a, local_b]
       з local_n кроків
       ───────────────────────────────────────────────────── */
    double h = (b - a) / (double)nprocs;  /* розмір підвідрізка */
    double local_a = a + rank * h;
    double local_b = local_a + h;

    /* Кількість локальних кроків (пропорційно) */
    long local_n = n / nprocs;
    if (rank < (int)(n % nprocs)) local_n++;  /* рівномірний розподіл залишку */

    MPI_Request req_send, req_recv;
    MPI_Status  status;

    double send_buf[2] = { local_a, local_b };
    double* recv_all = NULL;

    if (rank == 0) {
        /* Кореневий процес виділяє буфер для прийому меж від усіх */
        recv_all = (double*)malloc(2 * nprocs * sizeof(double));
        /* Своя пара */
        recv_all[0] = local_a;
        recv_all[1] = local_b;
    }

    if (rank != 0) {
        /* Не-кореневі процеси надсилають свої межі неблокуюче */
        MPI_Isend(send_buf, 2, MPI_DOUBLE, 0, 100 + rank,
            MPI_COMM_WORLD, &req_send);
    }

    /* 
       КРОК 6. Паралельне обчислення (поки йде обмін) */
    double t_trap_start = MPI_Wtime();
    double local_trap = local_trapezoid(fn_table[fn_id], local_a, local_b, local_n);
    double t_trap_end = MPI_Wtime();

    double t_simp_start = MPI_Wtime();
    double local_simp = local_simpson(fn_table[fn_id], local_a, local_b, local_n);
    double t_simp_end = MPI_Wtime();

    /* 
       КРОК 7. Завершення неблокуючих пересилань
       MPI_Wait чекає завершення операції, пов'язаної з req
        */
    if (rank == 0) {
        /* Кореневий процес приймає межі від решти */
        for (int src = 1; src < nprocs; src++) {
            MPI_Irecv(recv_all + 2 * src, 2, MPI_DOUBLE, src,
                100 + src, MPI_COMM_WORLD, &req_recv);
            MPI_Wait(&req_recv, &status);
        }
    }
    else {
        MPI_Wait(&req_send, &status);  /* чекаємо завершення надсилання */
    }

    /* 
       КРОК 8. Збір часткових результатів MPI_Reduce
       Сума всіх local_trap → global_trap на процесі 0
      */
    double global_trap = 0.0, global_simp = 0.0;
    double local_trap_time = t_trap_end - t_trap_start;
    double local_simp_time = t_simp_end - t_simp_start;
    double max_trap_time = 0.0, max_simp_time = 0.0;

    /* Редукція результатів (сума) */
    MPI_Reduce(&local_trap, &global_trap, 1, MPI_DOUBLE,
        MPI_SUM, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_simp, &global_simp, 1, MPI_DOUBLE,
        MPI_SUM, 0, MPI_COMM_WORLD);

    /* Редукція часу (максимум — реальний паралельний час) */
    MPI_Reduce(&local_trap_time, &max_trap_time, 1, MPI_DOUBLE,
        MPI_MAX, 0, MPI_COMM_WORLD);
    MPI_Reduce(&local_simp_time, &max_simp_time, 1, MPI_DOUBLE,
        MPI_MAX, 0, MPI_COMM_WORLD);

    /* 
       КРОК 9. Послідовна реалізація (тільки на процесі 0)
       Для порівняння ефективності
       */
    double seq_trap = 0.0, seq_simp = 0.0;
    double seq_trap_time = 0.0, seq_simp_time = 0.0;

    if (rank == 0) {
        double t0;

        t0 = MPI_Wtime();
        seq_trap = local_trapezoid(fn_table[fn_id], a, b, n);
        seq_trap_time = MPI_Wtime() - t0;

        t0 = MPI_Wtime();
        seq_simp = local_simpson(fn_table[fn_id], a, b, n);
        seq_simp_time = MPI_Wtime() - t0;
    }

    /* 
       КРОК 10. Виведення результатів (процес 0)
        */
    if (rank == 0) {
        double exact = analytical(fn_id, a, b);

        /*  Виведення в консоль  */
        printf("\n========================================\n");
        printf("  MPI Parallel Numerical Integration\n");
        printf("========================================\n");
        printf("  Function   : %s\n", fn_names[fn_id]);
        printf("  Interval   : [%.4f, %.4f]\n", a, b);
        printf("  Steps      : %ld\n", n);
        printf("  Processes  : %d\n\n", nprocs);

        printf("  --- Interval distribution ---\n");
        for (int i = 0; i < nprocs; i++) {
            printf("  Process %2d : [%.6f, %.6f]\n",
                i, recv_all[2 * i], recv_all[2 * i + 1]);
        }

        printf("\n  --- Integration results ---\n");
        printf("  Trapezoid  (parallel) : %+.15f\n", global_trap);
        printf("  Simpson    (parallel) : %+.15f\n", global_simp);
        printf("  Analytical (exact)    : %+.15f\n", exact);
        printf("  Error trap            :  %.3e\n", fabs(global_trap - exact));
        printf("  Error simpson         :  %.3e\n", fabs(global_simp - exact));

        printf("\n  --- Sequential baseline ---\n");
        printf("  Trapezoid  (seq)      : %+.15f\n", seq_trap);
        printf("  Simpson    (seq)      : %+.15f\n", seq_simp);

        printf("\n  --- Timing ---\n");
        printf("  Trap  parallel  : %.6f s\n", max_trap_time);
        printf("  Trap  sequential: %.6f s\n", seq_trap_time);
        printf("  Simp  parallel  : %.6f s\n", max_simp_time);
        printf("  Simp  sequential: %.6f s\n", seq_simp_time);
        printf("  Speedup trap    : %.3fx\n",
            seq_trap_time / (max_trap_time > 0 ? max_trap_time : 1e-9));
        printf("  Speedup simpson : %.3fx\n",
            seq_simp_time / (max_simp_time > 0 ? max_simp_time : 1e-9));
        printf("========================================\n\n");

        /* ── Запис у файл ── */
        write_results(OUTPUT_FILE,
            a, b, n, fn_id,
            global_trap, global_simp, exact, nprocs,
            max_trap_time, max_simp_time,
            seq_trap_time, seq_simp_time);

        free(recv_all);
    }

    /*  КРОК 11. Звільнення ресурсів MPI */
    MPI_Group_free(&world_group);
    MPI_Group_free(&group_A);
    MPI_Group_free(&group_B);

    if (comm_A != MPI_COMM_NULL) MPI_Comm_free(&comm_A);
    if (comm_B != MPI_COMM_NULL) MPI_Comm_free(&comm_B);
    MPI_Comm_free(&comm_split);

    /* Фіналізація MPI */
    MPI_Finalize();
    return 0;
}