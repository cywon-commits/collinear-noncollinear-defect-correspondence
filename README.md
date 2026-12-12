# collinear-noncollinear-defect-correspondence

공선–비공선 연속 전이에서 위상 결함(스커미온, 소용돌이, 도메인벽)이 어떻게 이어지는지에 대한 해석과 소규모 계산 자료.

연구 계획서(단계별 결론, 예측식, 근거 등급): https://claude.ai/artifact/RRTe7CnhAV6Q9tNXsFXDhC

자기장 아래의 전이(고원 ↔ Y/V, 표의 둘째 행, P4, P5, P11, P12)는 동반 논문으로 나눴다. 그 자료는 [plateau-junction-half-vortex](https://github.com/cywon-commits/plateau-junction-half-vortex)에서 이어 간다. 이 저장소의 해당 코드와 자료는 커밋 `ed2992e` 시점 그대로 남긴다.

## 핵심 주장

1. 공선–비공선 연속 전이에서 스커미온 수 Q는 비공선 성분의 소용돌이 2Q개를 강제하고, 역방향의 결과는 소용돌이 배치가 아니라 공선 축의 스커미온 수가 정한다.
2. 이 대응이 가역적인 범위는 강성비 λ = ρ_e/ρ_n 이 정하며, 문턱은 λ ≈ 1 이다.

## 다루는 세 전이

| 전이 | 공선 쪽 | 비공선 쪽 | 대응 |
| --- | --- | --- | --- |
| S² ↔ SO(3) | 스커미온 Q | ℤ₂ 소용돌이 | Σw = 2Q + w_∞, ν = 0 |
| 고원 ↔ Y/V | ℤ₃ 도메인벽 | 벽 + 소용돌이 | 접합 둘레 2πw + 3α ≡ 0; Y: 정수, V: 반정수 |
| Ising ↔ spin flop | Ising 벽, 스커미온 | 메론(소용돌이) | Q = N·Δp/2 = ½Σwp, 스커미온 → 바이메론 |

## 예측과 계산

모든 계산은 T=0 에서 에너지를 낮추는 완화이며 잡음이 없다. 등급: [증명] / [수치확인] / [추측].

| 번호 | 예측식 | 등급 | 계산 결과 | 그림 |
| --- | --- | --- | --- | --- |
| P1 | Σw = 2Q + w_∞ | [증명] | Q=1 → 영점 2개, Q=2 → 4개 | fig1, fig5 |
| P3 | 테두리 감김 m 에서 매끈한 상태는 \|Q\| = m/2, E → 4πρ | [증명] | m=2: Q = −1, E = 13.16, 13.02, 12.89, 12.82 (R = 8, 12, 16, 24; 4π = 12.57) | fig2 |
| P4, P5 | α_Y = 0, α_V = π | [수치확인] | 직선 벽 세 방향에서 0.000°, ±180.000°; V 접합 감김 −½, Y 접합 0 | fig4 |
| P6 | Q = ½Σwp | [증명] | Q = −1 유지, (w,p) = (+1,−1), (−1,+1) | fig3 |
| P7 | λ_c = 1 + [π / 2 ln(R/a)]², 일반 모드 c_m = m(m − Nλ) | [증명] | λ_c = 1.185, 1.124, 1.101 (R = 12, 24, 40), a ≈ 0.27; λ ≤ 1 감쇠율 = −j₀₁²/R_b² | fig6 |
| P8 | ΔE = 4πρ_n√(1−λ) (축 뒤집기 킨크) | [증명, 상한] | 격자 12.48, 8.59, 5.63, 2.89 (λ = 0, 0.5, 0.75, 0.9), 예측과 1% 이내 | fig7c |
| P9 | E_e = 2πQρ_e ln(R/ξ_e) + const | [증명] | 기울기 0.951 (예측 0.942), Q=2: 1.945 (예측 1.885) | fig7b |
| P10 | 영점은 n_z = −1/(2Q) 인 고리 위 (BP 무늬, R ≫ ξ_e, D_m = 0 에서. 얇은 벽 DMI 스커미온에서는 벽 쪽 n_z ≈ −0.1 ~ −0.35) | [증명] | Q=1: −0.494 (R=20), Q=2: −0.267 (R=14) | fig7a |
| P11 | Y: 공면 배위 공간이 원 둘 → α = 0; V: 원 하나 → α = π (4절 링크) | [증명, b → 0] | P5 와 같음 | fig4 |
| P12 | Y 접합의 벽 비틀림 Δ″ = Δ/(ℓr) | [수치확인, 코어 기제는 추측] | ℓ = 37.3, 37.9 (L = 96), 40.6 (L = 192) | fig7d |

| P14 | 세 결합 모형: ρ₁ = √3J′c², ρ₂ = J′(2c²+1)/√3, ρ₃ = J′(1−c²)/√3, c = 1/2g | [증명] | 격자 값과 0.1–0.6% 일치 | — |
| P15 | 축 기울기 문턱 (ρ₃−ρ₁)/ρ₂ = [π/2 ln(R/a)]², 즉 g = 1 바로 위 | [증명] | 스핀 모형: g = 1.15–1.20 (R = 11.6), 1.10–1.15 (R = 23.7) | — |
| P16 | 4차 강성 A = −(2π/3)(K − 27J₂)/√3 | [증명] | J₂ = 0: −1.9; J₂ = 0.12 (g = 0.3): +2.0 | — |

| P17 | E(R) = E_stab(R) + 2πQρ_e ln R: 캔팅 질서가 스커미온을 수축시키고 kR₀²/4 < 2πQρ_e 이면 붕괴 | [수치확인] | 유효 이론(n, e 자유): R = 16.1, 14.7, 13.2 (λ = 0, 0.03, 0.06), λ ≥ 0.15 붕괴; 접힘 예측 λ_c = 0.097 | fig8 |
| P18 | DMI + 이방성 안정화: ρ_e,c ≈ 0.39 D R₀ 에서 붕괴 (조화 규칙 D R₀/2 보다 낮음: 비조화 안정화와 작은 R 에서 줄어든 수축 압력) | [수치확인] | A: R₀ = 11.6, 0.135 < ρ_e,c < 0.140; B: R₀ = 16.7, 0.21 < ρ_e,c < 0.22; 붕괴 직전까지 영점 둘 (Σw = 2Q) | fig9 |
| P19 | 캔팅장에도 DMI (D_m = +D, 물리적 부호): 붕괴가 ρ_e,c ≈ 0.44 D R₀ 로 늦어짐. D_m = −D 는 변화 없음. 영점 개수는 유지, 위치는 D_m 에 따라 이동 (P10 은 D_m = 0 의 결과) | [수치확인] | 계산 A: 붕괴 0.150–0.155 (+D), 0.135–0.140 (0, −D); R = 12 고정 무늬에서 n_z = −0.27, −0.41, −0.54 | fig10 |
| P20 | 붕괴점 ρ_e,c ≈ (0.34–0.39) D R₀ (D/D_c = 0.67–0.95, D_c = 4√(AK_u)/π, A = ρ_n/2). 띠로 풀리는 문턱의 5% 안에서는 먼저 길쭉해졌다가 다시 둥글어져 늦게 붕괴. 끊어짐 없음 | [수치확인] | A 0.39, B 0.38, C 0.34 (ρ_e,c = 0.442), M 0.345; T2 (σ ≈ 0) 축 비 최대 2.16, ρ_e,c = 1.7–2.0 | fig12 |
| P23 | Σw = 2Q 의 국소판: 길쭉한 스커미온의 끝 뚜껑은 메론 (Q ≈ −1/2) 이고 영점 하나씩. 중성 짝이라 긴 띠의 캔팅 에너지는 길이에 무관 | [수치확인] | 가운데 1/3 의 Q: 21%, 13%, 9%; 띠 E_e/ρ_e = 11.18–11.20 (반길이 8–40) | — |
| P24 | 붕괴 규칙 ρ_e,c = max P/λ 를 측정한 재료로: 면적 구속으로 잰 복원 압력 P(R) 과 캔팅 하중 λ(R) | [수치확인] | P_max/(πDR₀) = 0.69, 0.71, 0.58, 0.45; 이완 하중 λ/2π ≈ 1 (A, B), 0.65–0.87 (C), 0.41–0.68 (M, 비선형); 예측 0.139, 0.21–0.23, 0.445, 0.713 vs 측정 (0.13,0.15], (0.21,0.22], 0.442, (0.70,0.75] | fig14 |
| P25 | 세 결합 스핀 모형: 공면 쪽 n 강성은 ρ₁ (λ = (4g²−1)/3). 영점 수, 메론 반쪽은 성립. 영점은 A 자리에 놓이고 B–C 결합 중점을 넘어 뛰며, Peierls 장벽 ΔE_P ≈ Aρ_e exp(−κ|G₁|ξ_e), |G₁| = 4π/3 (A 부격자) 가 붕괴를 막는다. λ_c 가 장벽이 작은 곳 (g ≈ 0.55) 에 오면 연속 규칙대로 붕괴 | [증명] 강성·대칭 / [수치확인] 장벽·붕괴 | ΔE_P/ρ_e = 0.36, 0.28, 0.17, 0.042, ≲0.005 (ξ_e 0.71–1.66), 정사각 격자는 ξ_e = 1.2 에서 16 배 작음, κ = 1.0 / 1.3; S1 은 λ = 0.52 까지 붕괴 없음, S3 는 λ ∈ (0.055, 0.070] 에서 붕괴 (예측 0.059) | fig15 |
| P21 | 열적 활성화 에너지 = 유한 원판 위 sine-Gordon 경계값 πρ_n min∫[β_s² + (1−λ)sin²β]ds; 킨크 4πρ_n√(1−λ) 는 ln(d/a)√(1−λ) ≫ 1 에서만 | [수치확인] | Langevin 3.61, 2.86, 2.62 (λ = 0.8, 0.9, 0.95) 대 3.49, 3.05, 2.82 | fig11 |
| P22 | 유한 속도로 ρ_e 를 올리면 붕괴가 늦어진다: ρ_coll − ρ_c ∝ (속도)^β, β = 0.56 ± 0.04 (안장-마디 정규형 2/3) | [수치확인] | 계산 C, 속도 6×10⁻⁷–2×10⁻⁵, ρ_c = 0.442 ± 0.006 | fig13 |

P13 (크기 선택 R* = √(A/πρ_e))은 스핀 모형 시험에서 확인되지 않았다: g = 0.56, J₂ = 0.075 에서 스커미온이 붕괴한다.

유도는 `notes/analytic-derivations.md`, 세 결합 모형의 계수는 `notes/three-coupling-model.md` 에 있다. 범위: 준정적 계산. n 은 크기만 느린 좌표로 갖는 BP 무늬로 다룬다(`notes/pinned-n-justification.md`). 범위 밖(후속): n 이 움직이는 왕복 동역학, 유한온도 전환율, SO(3) 대칭에서 스커미온을 안정화하는 방법.

## 폴더

- `src/` 모형과 완화 알고리즘
  - `s1_skyrmion_vortices.py` n 을 스커미온으로 고정한 e 의 GL 모형 (P1)
  - `s1b_so3_escape.py` 등방 SO(3) 틀 모형 (P3)
  - `s2_triangular.py` 삼각격자 Heisenberg + 쌍이차 + 자기장 (P4, P5)
  - `s3_bimeron.py` 이방성 + DMI 의 n 모형 (P6)
  - `s6_aniso.py` 비등방 틀 모형, 축 기울기 안정성 (P7)
  - `s7_three_coupling.py` 세 결합 삼각격자 모형 (J, J′ = gJ, J₂)
- `scripts/` 실행 스크립트 (난수 시드는 스크립트 안에 고정)
- `figures/` 그림 스크립트와 출력
- `data/` 완화된 상태(pickle)
- `tests/` 작은 계에서 P1, P7 을 확인하는 단위 테스트
- `notes/` 해석 유도 정리
- `manuscript/` 원고 (아직 없음)

## 재현

스크립트는 `data/` 에서 실행한다 (입출력 파일이 현재 폴더 기준).

```bash
pytest tests/                                   # P1, P7, P8, P10 작은 계 확인

cd data
python ../src/s1_skyrmion_vortices.py           # fig1
python ../src/s1b_so3_escape.py                 # s1b.pkl
python ../figures/fig2.py                       # fig2
python ../scripts/s2_run.py                     # s2.pkl (접합, 약 15분)
python ../scripts/s2_cont.py 0; python ../scripts/s2_cont.py 2      # V 접합 수렴
python ../scripts/s2_contY.py 1; python ../scripts/s2_contY.py 2    # Y 접합 수렴
python ../figures/fig4.py                       # fig4
python ../scripts/s2_wall.py                    # 직선 벽: 공유 부격자의 반전
python ../scripts/chk_wall.py                   # 접착각 α (벽 방향 0°, 90°, 20°)
python ../scripts/chk_Y.py                      # Y 접합 위상 무늬 (균일 초기조건)
python ../scripts/s3c.py 0.22 0.01 b            # s3c_b.pkl (K 급변)
python ../figures/fig3.py                       # fig3
python ../figures/fig5.py                       # fig5
python ../src/s6_aniso.py 26 1.0,1.1,1.15,1.2 a # 축 기울기 성장률 (R=12)
python ../figures/fig6.py                       # fig6
python ../scripts/p10_zero_positions.py 1:6,1:9,1:14,2:8        # 영점 위치와 E_e (r=-0.3)
python ../scripts/p10_zero_positions.py 1:20,2:14 -0.3
python ../scripts/p10_zero_positions.py 1:11,1:17 -0.08
python ../scripts/p8_kink_energy.py             # 축 뒤집기 킨크 에너지
python ../scripts/p7_pair_threshold.py 26 1.0,1.1,1.2,1.3       # 같은 부호 쌍(테두리 감김 2)의 문턱
python ../scripts/y_junction_lbfgs.py s2_Yuni.pkl s2_Y2.pkl     # Y 접합 상태의 수렴 확인
python ../scripts/y_junction_twist_profile.py   # 벽 비틀림 Δ(r) 와 맞춤
python ../figures/fig7.py                       # fig7
python ../scripts/m1_stiffness_and_vortex.py    # 세 결합 모형: 강성, n 둘레 소용돌이의 안정성 대 g
python ../scripts/m2_quartic_stiffness.py       # 4차 강성 A (J2 유무), Luttinger-Tisza 확인
python ../scripts/m3_stable_skyrmion.py 0.56 0.075 3    # 전체 완화: 스커미온 붕괴 (P13 반례)
python ../scripts/m4_energy_vs_radius_canted.py 0.56 0.0 4,6,8,11,15   # 공면 쪽 E(R)
python ../scripts/m5_zeros_in_spin_model.py     # 스핀 모형에서 e 의 소용돌이 위치
python ../scripts/p8_asymmetric_and_zeros.py    # 비대칭 팽이의 킨크 에너지, 준뉴턴 최소화로 본 소용돌이 위치
python ../scripts/y_junction_large.py 192       # 두 배 큰 계의 Y 접합 (s2_Yuni_L192.pkl)
gcc -O3 -march=native -o /tmp/relax_ne ../src/relax_ne.c -lm && gcc -O3 -march=native -o /tmp/relax3c ../src/relax3c.c -lm
python ../scripts/n2_backreaction.py            # n 과 e 모두 자유인 유효 이론: 수축과 붕괴 (약 5분)
python ../scripts/n2_backreaction.py 0.5,0.2 16 600000
python ../scripts/n2_backreaction.py pinned 9.6 300000
python ../scripts/n1_free_collapse.py confined  # 스핀 모형, 테두리만 고정
python ../figures/fig8.py                       # fig8
gcc -O3 -march=native -o /tmp/relax_dmi ../src/relax_dmi.c -lm
# DMI + 이방성 안정화의 붕괴 조건: 명령은 notes/dmi-anisotropy-collapse.md 끝에 있다
python ../figures/fig9.py                       # fig9
# 캔팅장의 DMI: 명령은 notes/dmi-on-canting-field.md 끝에 있다
python ../figures/fig10.py                      # fig10
# 남은 항목 (2026-12-11): notes/remaining-items-2026-12-11.md
gcc -O3 -march=native -o /tmp/langevin_frame ../src/langevin_frame.c -lm
python ../scripts/v1_langevin_barrier.py run    # Langevin 활성화 에너지
cd ../figures && python fig11.py && python fig12.py && python fig13.py && cd ../data
# 경로 의존성과 시간 간격 오류: notes/path-dependence-2026-12-11.md
```

`scripts/s3_slow_sweep.py` 는 K 를 천천히 바꾸는 시도이며, DMI 줄무늬 불안정 때문에 스커미온이 유지되지 않는다 (기록용).

`figures/fig6.py` 의 성장률 표는 `s6_aniso.py` 실행 출력에서 옮겨 적은 값이다 (R=24 의 pickle 은 저장되지 않았다).

## 요구 사항

Python 3, numpy, scipy, matplotlib, pytest.

## 라이선스

MIT
