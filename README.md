# SPICE2 Gummel-Poon 모델: 베이스 전하 $q_b$ 와 Newton-Raphson 야코비안

SPICE2(Nagel, 1975)의 Gummel-Poon BJT 모델에서 **정규화 베이스 전하 $q_b$** 를 구하는 비선형 식과,
회로 해석의 Newton-Raphson(NR) 반복에 들어가는 **야코비안**($\partial q_b/\partial V$, $g_m$, $g_o$)을
C 파일 하나로 구현했다. 코드에는 줄마다 주석을 달았고, 이 문서에는 각 식을 **왜 그렇게 썼는지**(물리적 판단 근거)를 정리했다.

## 빌드와 실행

```bash
make            # 또는: gcc -std=c99 -O2 -Wall -Wextra -o gp_qb gp_qb.c -lm
./gp_qb
```

| 파일 | 내용 |
|---|---|
| `gp_qb.c` | 핵심 함수 `gp_eval()` (qb와 야코비안) + 검증용 데모 3개 |
| `Makefile` | 빌드 스크립트 |

## 구현한 식

```math
\begin{aligned}
I_F &= I_S\left(e^{V_{BE}/N_F V_t}-1\right), \qquad I_R = I_S\left(e^{V_{BC}/N_R V_t}-1\right) \\
q_1 &= \frac{1}{1 - V_{BC}/V_{AF} - V_{BE}/V_{AR}}, \qquad q_2 = \frac{I_F}{I_{KF}} + \frac{I_R}{I_{KR}} \\
q_b &= \frac{q_1}{2}\left(1 + \sqrt{1 + 4q_2}\right), \qquad I_{CT} = \frac{I_F - I_R}{q_b}
\end{aligned}
```

`gp_eval()` 의 주석 (1)–(7) 이 아래 각 절과 연결된다.

---

## 1. $q_b$ 의 의미 — 적분 전하 제어 관계

**선택**: 수송 전류를 $I_{CT} = (I_F - I_R)/q_b$ 로 쓴다.

**근거**: Gummel의 적분 전하 제어 관계(ICCR)에 따르면 베이스를 건너는 전자 전류는
베이스의 다수 캐리어(정공) 총량 $Q_B$ 에 반비례한다 ($D_n$ 이 일정하다고 볼 때).

```math
I_{CT} = \frac{q^2 A^2 D_n n_i^2}{Q_B}\left(e^{V_{BE}/V_t} - e^{V_{BC}/V_t}\right)
```

영 바이어스 값 $Q_{B0}$ 로 정규화하면 $I_S = q^2A^2D_nn_i^2/Q_{B0}$, $q_b = Q_B/Q_{B0}$ 가 되어 위 식이 나온다.
즉 Early 효과와 고주입 같은 비이상성이 모두 **"베이스 전하가 얼마나 변했는가"라는 양 하나**로 모인다.
$q_b = 1$ 이면 Ebers-Moll 모델로 돌아간다. 베이스 전하는 세 부분의 합이다.

```math
q_b = \underbrace{1 + \frac{\Delta Q_{JE}}{Q_{B0}} + \frac{\Delta Q_{JC}}{Q_{B0}}}_{q_1} \; + \; \underbrace{\frac{Q_F + Q_R}{Q_{B0}}}_{\text{injected}}
```

영 바이어스 전하 1, 공핍층 폭 변화에 따른 증감($q_1$, 2절), 주입된 캐리어(3절).

## 2. $q_1$ — Early 효과 (공핍층에 의한 베이스 폭 변조)

**선택**: $q_1 = 1/(1 - V_{BC}/V_{AF} - V_{BE}/V_{AR})$ (역수형)

**근거**:

공핍층 폭이 바뀌면 중성 베이스 폭이 바뀌고, 그만큼 베이스 다수 캐리어 전하가 바뀐다.
공핍 전하를 1차로 선형화하면 $\Delta Q_{JE} \approx C_{JE}V_{BE}$, $\Delta Q_{JC} \approx C_{JC}V_{BC}$ 이므로

```math
q_1 \approx 1 + \frac{V_{BE}}{V_{AR}} + \frac{V_{BC}}{V_{AF}}, \qquad V_{AF} = \frac{Q_{B0}}{C_{JC}}, \quad V_{AR} = \frac{Q_{B0}}{C_{JE}}
```

즉 Early 전압은 "영 바이어스 베이스 전하 ÷ 해당 접합의 공핍 커패시턴스"다.
순방향 활성($V_{BC} < 0$)이면 B-C 공핍층이 베이스를 파고들어 $q_1 < 1$ 이 되고 전류가 커진다.

SPICE2는 이 1차식 대신 **역수형**을 쓴다 (1차 항까지는 같다). 이유는 두 가지다.

1. **출력 특성이 정확히 직선이 된다.** 순방향 활성에서 $I_{CT} \propto 1/q_1 = 1 - V_{BC}/V_{AF} - V_{BE}/V_{AR}$ 이므로
   $V_{BE}$ 를 고정하면 $I_C$ 는 $V_{CE}$ 에 대해 직선이고, 그 연장선은 $V_{CB} = -V_{AF}(1 - V_{BE}/V_{AR})$
   ($V_{AR} = \infty$ 이면 정확히 $-V_{AF}$)에서 0이 된다. VAF를 "출력 곡선 연장선의 절편"으로 측정하는 정의와 그대로 맞는다.
2. **정상 동작 범위에 특이점이 없다.** 1차식을 그대로 분모에 쓰면 $V_{CB} \approx V_{AF}$ (수십 V, 실제로 걸 수 있는 전압)에서
   $q_1 \to 0$, $I_C \to \infty$ 가 된다. 역수형의 특이점은 접합이 $V_{AF}$ 나 $V_{AR}$ 만큼 **순방향**으로 걸려야 나타나는데,
   순바이어스는 지수 전류 때문에 1 V 안팎에 묶이므로 보통의 파라미터에서는 도달하지 않는다.

## 3. $q_2$ — 고주입 (knee 전류)

**선택**: $q_2 = I_F/I_{KF} + I_R/I_{KR}$

**근거**: 베이스에 주입된 전자는 전하 중성 때문에 같은 양의 정공을 끌어들인다.
그래서 주입이 커지면 $Q_B$ 가 늘고, 1절에 의해 $I_{CT}$ 가 덜 늘어난다 (β roll-off).
순방향 확산 전하는 전이 시간 × 순방향 수송 전류, 즉 $Q_F = \tau_F I_F/q_b$ 이므로 ($\tau_F$ 를 일단 상수로 보면)

```math
\frac{Q_F}{Q_{B0}} = \frac{\tau_F I_F}{Q_{B0}\,q_b} = \frac{I_F/I_{KF}}{q_b}, \qquad I_{KF} \equiv \frac{Q_{B0}}{\tau_F}
```

즉 **IKF는 "주입 전하가 영 바이어스 베이스 전하와 맞먹게 되는 전류"** 다. 역방향($I_R$, $I_{KR}$, $\tau_R$)도 같다.

두 극한 (실행 결과 [1]에서 확인):

| 영역 | $q_b$ | $I_C$ | 기울기 |
|---|---|---|---|
| 저주입 $q_2 \ll 1$ | $\approx q_1$ | $\propto e^{V_{BE}/V_t}$ | 약 60 mV/dec |
| 고주입 $q_2 \gg 1$ | $\approx q_1\sqrt{q_2}$ | $\approx \sqrt{I_S I_{KF}}\, e^{V_{BE}/2V_t}/q_1$ | 약 120 mV/dec |

두 점근선은 $I_F = I_{KF}$ 에서 만난다. 그래서 IKF를 knee 전류라 부른다.
고주입 기울기 $2V_t$ 는 고주입 해석(Webster 효과)의 결과와 같다.

## 4. $q_b$ — 전하 균형식과 양의 근

**선택**: $q_b = \frac{q_1}{2}\left(1+\sqrt{1+4q_2}\right)$ 를 닫힌 형태로 바로 계산한다.

**근거**:

**(1) 반복이 필요 없다.** 2, 3절을 합친 전하 균형은 $q_b$ 가 자기 자신에 의존하는 비선형 식이지만 2차식이다.

```math
q_b = q_1 + \frac{q_1^2\, q_2}{q_b} \quad\Longleftrightarrow\quad q_b^2 - q_1 q_b - q_1^2 q_2 = 0
```

근의 공식으로 풀리므로 소자 평가 안에 별도의 반복(inner loop)이 없다. 전하는 양수여야 하므로 양의 근만 물리적이다.

**(2) 왜 $q_2$ 앞에 $q_1^2$ 이 붙는가.** 3절처럼 $\tau_F$ 를 상수로 두면 균형식은 $q_b = q_1 + q_2/q_b$ 이고
해는 $q_b = q_1/2 + \sqrt{q_1^2/4 + q_2}$ 이다 (문헌에서 흔히 보는 형태). 이 경우 고주입에서 $q_b \to \sqrt{q_2}$ 가 되어
$q_1$, 즉 Early 효과가 사라진다.
그런데 확산 전이 시간은 $\tau_F = W_B^2/2D_n$ 으로 중성 베이스 폭의 제곱에 비례하고,
균일 도핑 베이스에서는 $q_1 = W_B/W_{B0}$ 이다. 따라서 $\tau_F = \tau_{F0}\,q_1^2$ 를 넣으면 위의 SPICE2 식이 **정확히** 나온다.
그 결과

- $q_b = q_1 \times \frac{1}{2}\left(1+\sqrt{1+4q_2}\right)$ 로 **Early 인자와 고주입 인자가 곱으로 분리**된다. VAF와 IKF를 서로 독립적으로 추출할 수 있다.
- 고주입에서도 $I_C \propto 1/q_1 \propto 1/W_B$ 가 유지된다. 고주입 해석 $I_C = 2qAD_nn_i\,e^{V_{BE}/2V_t}/W_B$ 의 $1/W_B$ 의존성과 맞는다.

> 이 $\tau \propto W_B^2$ 해석은 SPICE2 식을 물리적으로 읽는 한 방법으로, 여기서 직접 유도한 것이다.
> SPICE의 확산 전하 $Q_{DE} = T_F I_F/q_b$ 에는 $q_1^2$ 인자가 없으므로, SPICE 모델 전체가 이 가정으로 일관되게 만들어진 것은 아니다.

**(3) 방어 코드.** 역바이어스에서 $I_F \to -I_S$ 이므로 정상적인 파라미터에서는 항상 $1 + 4q_2 > 0$ 이다.
그래도 비정상 입력에 대비해 $1 + 4q_2 < 0$ 이면 0으로 자르고, 그때는 제곱근을 1로 두어 야코비안의 0 나눗셈을 막는다
(SPICE 구현과 같은 처리).

## 5. NR 야코비안

**선택**: 수치 미분 대신 해석적 미분을 쓴다.

**근거**:

- NR이 2차 수렴하려면 야코비안이 잔차 함수의 **정확한** 미분이어야 한다. 실행 결과 [3]에서 정확한 $g_m$ 은 5회, $\partial q_b/\partial V$ 를 빼먹은 미분은 29회 걸린다.
- SPICE는 DC 해에서 구한 $g_m$, $g_o$ 를 그대로 AC 소신호 모델로 쓴다. 미분이 틀리면 소신호 이득과 출력 저항도 틀린다.
- 수치 미분은 접합 전압마다 모델을 두 번씩 더 계산해야 하고, 절단·반올림 오차가 섞인다.

### 5.1 $\partial q_b/\partial V$ — 음함수 미분

$F(q_b, V) = q_b^2 - q_1 q_b - q_1^2 q_2 = 0$ 이므로

```math
\frac{\partial q_b}{\partial V} = -\frac{\partial F/\partial V}{\partial F/\partial q_b}, \qquad \frac{\partial F}{\partial q_b} = 2q_b - q_1 = q_1\sqrt{1+4q_2}
```

여기에 $\partial q_1/\partial V_{BE} = q_1^2/V_{AR}$, $\partial q_2/\partial V_{BE} = g_{BE}/I_{KF}$ ($g_{BE} = dI_F/dV_{BE}$),
그리고 근의 공식에서 바로 나오는 항등식 $q_b + 2q_1q_2 = q_b\sqrt{1+4q_2}$ 를 쓰면

```math
\frac{\partial q_b}{\partial V_{BE}} = q_1\left(\frac{q_b}{V_{AR}} + \frac{g_{BE}/I_{KF}}{\sqrt{1+4q_2}}\right), \qquad
\frac{\partial q_b}{\partial V_{BC}} = q_1\left(\frac{q_b}{V_{AF}} + \frac{g_{BC}/I_{KR}}{\sqrt{1+4q_2}}\right)
```

괄호 안 첫 항은 공핍층(Early), 둘째 항은 주입 전하(고주입)의 변화다. 2, 3절의 물리가 미분에도 그대로 나타난다.

### 5.2 $I_{CT}$ 의 야코비안 → $g_m$, $g_o$

몫의 미분으로

```math
\frac{\partial I_{CT}}{\partial V_{BE}} = \frac{g_{BE} - I_{CT}\,\partial q_b/\partial V_{BE}}{q_b}, \qquad
\frac{\partial I_{CT}}{\partial V_{BC}} = -\frac{g_{BC} + I_{CT}\,\partial q_b/\partial V_{BC}}{q_b}
```

SPICE는 $(V_{BE}, V_{CE})$ 를 제어 전압으로 쓰므로 $V_{BC} = V_{BE} - V_{CE}$ 를 대입한다.

```math
g_o = \frac{\partial I_{CT}}{\partial V_{CE}} = -\frac{\partial I_{CT}}{\partial V_{BC}}, \qquad
g_m = \frac{\partial I_{CT}}{\partial V_{BE}}\bigg|_{V_{CE}} = \frac{\partial I_{CT}}{\partial V_{BE}} + \frac{\partial I_{CT}}{\partial V_{BC}}
```

NR의 매 반복에서 BJT는 이 두 컨덕턴스와 등가 전류원 $I_{eq} = I_{CT} - g_m V_{BE} - g_o V_{CE}$ 로 선형화되어
MNA 행렬에 들어간다 (companion model).

### 5.3 초기값

데모의 NR은 $q_b = 1$ (Ebers-Moll) 일 때의 정확한 해 $V_{BE,0} = N_F V_t \ln(I/I_S + 1)$ 에서 출발한다.
이상적 다이오드 법칙에서 시작해, 베이스 전하에 의한 보정만 NR이 찾게 하는 것이다.

## 6. 실행 결과

예제 파라미터: IS = 0.1 fA, NF = NR = 1, VAF = 50 V, VAR = 10 V, IKF = 10 mA, IKR = 1 mA, $V_t$ = 25.86 mV (27 °C)

```
[1] Vbe 에 따른 qb (Vce = 2.0 V)
  Vbe[V]   q1        q2         qb        Ict[A]     slope[mV/dec]
  0.50   1.02041  2.486e-06    1.0204   2.436e-08     59.7
  0.60   1.03306  1.187e-04    1.0332   1.149e-06     59.8
  0.70   1.04603  5.670e-03    1.0519   5.390e-05     60.1
  0.80   1.05932  2.708e-01    1.2942   2.093e-03     70.6
  0.90   1.07296  1.294e+01    4.4326   2.918e-02    105.3
  1.00   1.08696  6.178e+02   27.5664   2.241e-01    117.5

[2] 야코비안 검증: 해석해 vs 중앙차분 (상대오차)
  region       Vbe    Vbc      qb     dqb/dVbe  dqb/dVbc  dIct/dVbe dIct/dVbc
  FA low-inj   0.60  -1.40    1.033    7.8e-10   2.4e-09   2.8e-10   3.5e-09
  FA high-inj  0.90  -1.10    4.433    5.3e-11   1.2e-09   3.9e-11   1.5e-09
  saturation   0.80   0.70    1.391    1.2e-10   2.4e-10   1.4e-10   1.9e-10
  reverse     -1.00   0.80    2.048    1.8e-10   8.8e-11   3.4e-10   9.3e-11

[3] NR: Vce = 2.0 V 에서 Ict = 20 mA 가 되는 Vbe 찾기 (정확한 gm)
   k   Vbe[V]           Ict[A]            rel. residual
   0   0.851714896042   9.377942125e-03   5.3e-01
   1   0.895878554122   2.665603867e-02   3.3e-01
   2   0.884569838014   2.068871062e-02   3.4e-02
   3   0.883107362304   2.000990212e-02   5.0e-04
   4   0.883085715509   2.000000213e-02   1.1e-07
   5   0.883085710850   2.000000000e-02   3.6e-15
  -> 정확한 야코비안: 5 회,  qb 미분을 빼먹은 야코비안: 29 회
```

- **[1]** 저주입에서는 $q_b \approx q_1$, 기울기 약 60 mV/dec. $I_F$ 가 $I_{KF}$ (10 mA, $V_{BE} \approx$ 0.83 V)를 넘으면 $q_b$ 가 커지고 기울기가 120 mV/dec 쪽으로 간다.
- **[2]** 순방향 활성(저·고주입), 포화, 역방향 활성의 네 영역 모두에서 해석적 야코비안과 중앙 차분의 상대오차가 $10^{-8}$ 미만이다. 유도한 식과 코드가 일치한다.
- **[3]** 정확한 $g_m$ 을 쓰면 잔차가 $5\times10^{-4} \to 10^{-7} \to 10^{-15}$ 처럼 매 반복 대략 제곱으로 준다 (2차 수렴).
  $\partial q_b/\partial V$ 를 빼먹으면 $g_m$ 을 과대평가해 매번 덜 움직이고, 잔차가 반복마다 약 0.4배씩만 준다 (선형 수렴, 29회).

## 7. 단순화한 것 / 한계

- 다루는 범위는 $q_b$ 와 수송 전류 $I_{CT}$ 까지다. 베이스 전류(BF, BR, ISE, NE, ISC, NC), 기생 저항(RB, RE, RC),
  전하·커패시턴스(TF, TR, CJE, CJC), excess phase, 온도 의존성은 넣지 않았다.
- SPICE의 접합 전압 제한(`pnjlim`)과 GMIN은 넣지 않았다. 데모에서는 물리적으로 정한 초기값(5.3절)으로 대신한다.
- $q_1$ 의 분모 $1 - V_{BC}/V_{AF} - V_{BE}/V_{AR}$ 가 0 이하가 되는 경우는 막지 않았다 (SPICE2 식 그대로).
  VAR을 순바이어스 크기(1 V 안팎)에 가깝게 주면 문제가 된다.
- $q_1$ 은 공핍 전하의 1차 근사다. 실제 공핍 전하는 전압에 대해 비선형이므로 넓은 전압 범위에서는 오차가 커진다.
- Kirk 효과(고전류에서의 베이스 확장)와 고주입에서의 $\tau_F$ 변화는 이 모델에 없다.

## 참고문헌

1. H. K. Gummel and H. C. Poon, "An Integral Charge Control Model of Bipolar Transistors,"
   *Bell Syst. Tech. J.*, vol. 49, no. 5, pp. 827–852, 1970.
2. L. W. Nagel, "SPICE2: A Computer Program to Simulate Semiconductor Circuits,"
   Memo. UCB/ERL M520, University of California, Berkeley, May 1975.
3. Qucs Technical Documentation, "Bipolar Junction Transistor" (SGP 모델 식과 도함수),
   https://qucs.sourceforge.net/tech/node70.html
4. ngspice 소스 `src/spicelib/devices/bjt/bjtload.c` (SPICE3 계열 구현)
