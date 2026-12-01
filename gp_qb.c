/*
 * gp_qb.c -- SPICE2 Gummel-Poon 모델의 베이스 전하 qb 와 NR 야코비안
 *
 * SPICE2 (Nagel, 1975) 의 Gummel-Poon BJT 모델에서
 *   (1) 정규화 베이스 전하 qb 를 구하는 비선형 식
 *   (2) Newton-Raphson(NR) 반복에 필요한 야코비안 (dqb/dV, gm, go)
 * 만 떼어 내 최소한으로 구현했다. 같은 식이 SPICE3/ngspice 의 bjtload.c 에도 있다.
 * 각 식을 왜 이렇게 썼는지(물리적 근거)는 README.md 에 정리했다.
 *
 * 빌드: make     (또는 gcc -std=c99 -O2 -Wall -Wextra -o gp_qb gp_qb.c -lm)
 * 실행: ./gp_qb
 */

#include <math.h>   /* exp, log, sqrt, fabs */
#include <stdio.h>  /* printf */

/* 열전압 Vt = kT/q [V], T = 300.15 K (SPICE 의 기본 공칭 온도 27 °C) */
#define VT (1.380649e-23 * 300.15 / 1.602176634e-19)

/* ---------------------------------------------------------------------
 * 모델 파라미터 (qb 계산에 필요한 것만)
 * SPICE 처럼 VAF, VAR, IKF, IKR 은 '역수'로 저장한다.
 * 역수 = 0 이 "파라미터 = 무한대 = 그 효과 없음" 을 뜻하게 되어,
 * 효과를 켜고 끌 때 if 분기 없이 같은 식 하나로 처리할 수 있다.
 * --------------------------------------------------------------------- */
typedef struct {
    double is;    /* IS    : 수송 포화 전류 [A]                          */
    double nf;    /* NF    : 순방향 방출 계수 (이상적이면 1)             */
    double nr;    /* NR    : 역방향 방출 계수 (이상적이면 1)             */
    double ova;   /* 1/VAF : 순방향 Early 전압의 역수 [1/V] (0 = 무한대) */
    double ovb;   /* 1/VAR : 역방향 Early 전압의 역수 [1/V] (0 = 무한대) */
    double oik;   /* 1/IKF : 순방향 knee 전류의 역수 [1/A] (0 = 무한대)  */
    double oikr;  /* 1/IKR : 역방향 knee 전류의 역수 [1/A] (0 = 무한대)  */
} GPModel;

/* ---------------------------------------------------------------------
 * 바이어스 점 하나 (Vbe, Vbc) 에서 계산한 값
 * --------------------------------------------------------------------- */
typedef struct {
    double cbe, gbe;  /* IF = IS(exp(Vbe/NF·Vt) - 1) [A] 와 dIF/dVbe [S] */
    double cbc, gbc;  /* IR = IS(exp(Vbc/NR·Vt) - 1) [A] 와 dIR/dVbc [S] */
    double q1;        /* 공핍층 항 (Early 효과)                          */
    double q2;        /* 주입 전하 항 (고주입)                           */
    double qb;        /* 정규화 베이스 전하 QB/QB0                       */
    double dqbdve;    /* dqb/dVbe [1/V]                                  */
    double dqbdvc;    /* dqb/dVbc [1/V]                                  */
    double ict;       /* 수송 전류 Ict = (IF - IR)/qb [A]                */
    double gm;        /* dIct/dVbe, Vce 고정 [S]  <- NR 야코비안 원소    */
    double go;        /* dIct/dVce, Vbe 고정 [S]  <- NR 야코비안 원소    */
} GPState;

/* ---------------------------------------------------------------------
 * 접합 하나의 이상 확산 전류 i 와 그 미분 g = di/dv
 * --------------------------------------------------------------------- */
static void junction(double is, double n, double v, double *i, double *g)
{
    double nvt = n * VT;        /* 방출 계수를 곱한 유효 열전압 [V]               */
    double ev  = exp(v / nvt);  /* 볼츠만 인자: 접합 가장자리 소수 캐리어 농도 비 */
    *i = is * (ev - 1.0);       /* 순바이어스에서 지수 증가, 역바이어스에서 -IS   */
    *g = is * ev / nvt;         /* 해석적 미분 (수치 미분을 쓰지 않는다)          */
}

/* ---------------------------------------------------------------------
 * 핵심 함수: qb, dqb/dV, Ict, gm, go 를 계산한다.
 * --------------------------------------------------------------------- */
static void gp_eval(const GPModel *m, double vbe, double vbc, GPState *s)
{
    double arg, sq;  /* 판별식 1 + 4·q2 와 그 제곱근 */

    /* (1) 두 접합의 이상 확산 전류와 컨덕턴스 */
    junction(m->is, m->nf, vbe, &s->cbe, &s->gbe);
    junction(m->is, m->nr, vbc, &s->cbc, &s->gbc);

    /* (2) q1: 공핍층 폭이 변해 중성 베이스 폭이 바뀌는 효과 (Early).
     *     1차 근사 1 + Vbe/VAR + Vbc/VAF 의 '역수형' 을 쓴다 -> README 2절 */
    s->q1 = 1.0 / (1.0 - m->ova * vbc - m->ovb * vbe);

    /* (3) q2: 주입된 소수 캐리어 전하를 knee 전류로 정규화한 항 -> README 3절 */
    s->q2 = m->oik * s->cbe + m->oikr * s->cbc;

    /* (4) qb: 전하 균형 qb = q1 + q1²·q2/qb, 즉 qb² - q1·qb - q1²·q2 = 0 의
     *     양의 근. 2차식이라 반복 없이 근의 공식으로 바로 풀린다 -> README 4절 */
    arg = 1.0 + 4.0 * s->q2;             /* 판별식을 q1² 으로 나눈 값               */
    if (arg < 0.0) arg = 0.0;            /* 방어: 음수의 제곱근을 막는다             */
    sq = (arg > 0.0) ? sqrt(arg) : 1.0;  /* 방어: arg = 0 이면 1 로 두어 (5)의 0 나눗셈을 막는다 */
    s->qb = 0.5 * s->q1 * (1.0 + sq);    /* qb = (q1/2)·(1 + sqrt(1 + 4·q2))        */

    /* (5) qb 의 야코비안 (음함수 미분으로 유도 -> README 5절)
     *     괄호 안 첫 항 = Early(q1) 의 변화, 둘째 항 = 주입 전하(q2) 의 변화 */
    s->dqbdve = s->q1 * (s->qb * m->ovb + m->oik  * s->gbe / sq);  /* dqb/dVbe */
    s->dqbdvc = s->q1 * (s->qb * m->ova + m->oikr * s->gbc / sq);  /* dqb/dVbc */

    /* (6) 수송 전류: Gummel 의 적분 전하 제어 관계 -> README 1절 */
    s->ict = (s->cbe - s->cbc) / s->qb;

    /* (7) Ict 의 야코비안 (몫의 미분)
     *       dIct/dVbe =  (gbe - Ict·dqb/dVbe)/qb
     *       dIct/dVbc = -(gbc + Ict·dqb/dVbc)/qb
     *     SPICE 는 (Vbe, Vce) 를 제어 전압으로 스탬프하므로 Vbc = Vbe - Vce 를 대입한다. */
    s->go = (s->gbc + s->ict * s->dqbdvc) / s->qb;          /* go = -dIct/dVbc            */
    s->gm = (s->gbe - s->ict * s->dqbdve) / s->qb - s->go;  /* gm = dIct/dVbe + dIct/dVbc */
}

/* 상대오차 |a - b| / |a| */
static double relerr(double a, double b)
{
    return fabs(a - b) / fabs(a);
}

/* ---------------------------------------------------------------------
 * 검증: 해석적 야코비안 vs 중앙 차분 [f(x+h) - f(x-h)] / 2h
 * --------------------------------------------------------------------- */
static void check(const GPModel *m, const char *region, double vbe, double vbc)
{
    const double h = 1e-6;      /* 차분 간격 [V]: Vt(약 26 mV)보다 충분히 작게 */
    GPState s, p, n;            /* 기준점, +h, -h 에서의 결과 */
    double qbe, qbc, ibe, ibc;  /* 수치 미분 값 */

    gp_eval(m, vbe, vbc, &s);            /* 기준점: 해석적 야코비안 */

    gp_eval(m, vbe + h, vbc, &p);        /* Vbe 방향으로 +h, -h */
    gp_eval(m, vbe - h, vbc, &n);
    qbe = (p.qb  - n.qb)  / (2.0 * h);   /* dqb/dVbe  (수치) */
    ibe = (p.ict - n.ict) / (2.0 * h);   /* dIct/dVbe (수치) */

    gp_eval(m, vbe, vbc + h, &p);        /* Vbc 방향으로 +h, -h */
    gp_eval(m, vbe, vbc - h, &n);
    qbc = (p.qb  - n.qb)  / (2.0 * h);   /* dqb/dVbc  (수치) */
    ibc = (p.ict - n.ict) / (2.0 * h);   /* dIct/dVbc (수치) */

    /* gm, go 를 (Vbe, Vbc) 편미분으로 되돌려 비교:
     *   dIct/dVbe = gm + go,   dIct/dVbc = -go */
    printf("  %-11s %5.2f %6.2f %8.3f   %8.1e  %8.1e  %8.1e  %8.1e\n",
           region, vbe, vbc, s.qb,
           relerr(s.dqbdve, qbe), relerr(s.dqbdvc, qbc),
           relerr(s.gm + s.go, ibe), relerr(-s.go, ibc));
}

/* ---------------------------------------------------------------------
 * NR 데모: Vce 를 고정하고 Ict(Vbe) = target 이 되는 Vbe 를 찾는다.
 *   exact = 1 : 정확한 야코비안 gm
 *   exact = 0 : qb 를 상수로 보고 dqb/dV 를 빼먹은 야코비안 (비교용)
 * 반환: 수렴에 걸린 반복 횟수 (실패하면 -1)
 * --------------------------------------------------------------------- */
static int newton(const GPModel *m, double vce, double target, int exact, int verbose)
{
    /* 초기값: qb = 1 (Ebers-Moll) 일 때의 정확한 해.
     * 이상적 다이오드 법칙에서 출발해 qb 에 의한 보정만 NR 이 찾게 한다. */
    double vbe = m->nf * VT * log(target / m->is + 1.0);
    int k;

    for (k = 0; k <= 100; k++) {
        GPState s;
        double f, df;

        gp_eval(m, vbe, vbe - vce, &s);           /* Vbc = Vbe - Vce          */
        f = s.ict - target;                       /* 잔차 (0 이 되어야 한다)  */
        if (verbose)                              /* 반복 과정 출력           */
            printf("  %2d   %.12f   %.9e   %.1e\n", k, vbe, s.ict, fabs(f) / target);
        if (fabs(f) < 1e-12 * target) return k;   /* 수렴: 상대 잔차 < 1e-12  */

        df = exact ? s.gm                         /* 정확한 dIct/dVbe (Vce 고정) */
                   : (s.gbe - s.gbc) / s.qb;      /* qb 를 상수로 본 '틀린' 미분 */
        vbe -= f / df;                            /* NR 갱신: 접선의 영점으로 이동 */
    }
    return -1;                                    /* 100 회 안에 수렴 실패 */
}

int main(void)
{
    GPModel m;                /* 예제 NPN: 값은 임의로 고른 '그럴듯한' 소신호 소자 */
    const double vce = 2.0;   /* 데모 전체에서 Vce = 2 V 고정 (순방향 활성)         */
    int i, k_exact, k_approx;

    m.is   = 1e-16;           /* IS  = 0.1 fA */
    m.nf   = 1.0;             /* NF  = 1      */
    m.nr   = 1.0;             /* NR  = 1      */
    m.ova  = 1.0 / 50.0;      /* VAF = 50 V   */
    m.ovb  = 1.0 / 10.0;      /* VAR = 10 V   */
    m.oik  = 1.0 / 10e-3;     /* IKF = 10 mA  */
    m.oikr = 1.0 / 1e-3;      /* IKR = 1 mA   */

    /* [1] qb 의 물리적 거동: 저주입이면 qb ~ q1, 고주입이면 qb ~ q1·sqrt(q2) */
    printf("[1] Vbe 에 따른 qb (Vce = %.1f V)\n", vce);
    printf("  Vbe[V]   q1        q2         qb        Ict[A]     slope[mV/dec]\n");
    for (i = 0; i <= 5; i++) {
        GPState s;
        double vbe = 0.5 + 0.1 * i;                  /* 0.5 V ~ 1.0 V          */
        gp_eval(&m, vbe, vbe - vce, &s);             /* Vbc = Vbe - Vce        */
        printf("  %.2f   %.5f  %9.3e  %8.4f  %10.3e   %6.1f\n",
               vbe, s.q1, s.q2, s.qb, s.ict,
               1e3 * log(10.0) * s.ict / s.gm);      /* dVbe/dlog10(Ict) = ln10·Ict/gm */
    }

    /* [2] 해석적 야코비안 검증: 네 동작 영역에서 중앙 차분과 비교 */
    printf("\n[2] 야코비안 검증: 해석해 vs 중앙차분 (상대오차)\n");
    printf("  region       Vbe    Vbc      qb     dqb/dVbe  dqb/dVbc  dIct/dVbe dIct/dVbc\n");
    check(&m, "FA low-inj",   0.60, -1.40);   /* 순방향 활성, 저주입 */
    check(&m, "FA high-inj",  0.90, -1.10);   /* 순방향 활성, 고주입 */
    check(&m, "saturation",   0.80,  0.70);   /* 포화                */
    check(&m, "reverse",     -1.00,  0.80);   /* 역방향 활성         */

    /* [3] NR 수렴: 정확한 야코비안 vs qb 미분을 빼먹은 야코비안 */
    printf("\n[3] NR: Vce = %.1f V 에서 Ict = 20 mA 가 되는 Vbe 찾기 (정확한 gm)\n", vce);
    printf("   k   Vbe[V]           Ict[A]            rel. residual\n");
    k_exact  = newton(&m, vce, 20e-3, 1, 1);
    k_approx = newton(&m, vce, 20e-3, 0, 0);
    printf("  -> 정확한 야코비안: %d 회,  qb 미분을 빼먹은 야코비안: %d 회\n", k_exact, k_approx);

    return 0;
}
