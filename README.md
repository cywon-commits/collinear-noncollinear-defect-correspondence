# collinear-noncollinear-defect-correspondence

공선–비공선 연속 전이에서 위상 결함(스커미온, 소용돌이, 도메인벽)이 어떻게 이어지는지에 대한 해석과 소규모 계산 자료.

연구 계획서(단계별 결론, 예측식, 근거 등급): https://claude.ai/artifact/RRTe7CnhAV6Q9tNXsFXDhC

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
| P7 | λ_c = 1 + [π / 2 ln(R/a)]² | [수치확인] | λ_c = 1.185, 1.124, 1.101 (R = 12, 24, 40), a ≈ 0.27 | fig6 |

미확인: 유한온도 전환율, 스커미온 위의 e 에 대한 선형 문제와 4차 항 단계, 벽 단면의 해석해, Y 접합 위상 무늬의 원인.

## 폴더

- `src/` 모형과 완화 알고리즘
  - `s1_skyrmion_vortices.py` n 을 스커미온으로 고정한 e 의 GL 모형 (P1)
  - `s1b_so3_escape.py` 등방 SO(3) 틀 모형 (P3)
  - `s2_triangular.py` 삼각격자 Heisenberg + 쌍이차 + 자기장 (P4, P5)
  - `s3_bimeron.py` 이방성 + DMI 의 n 모형 (P6)
  - `s6_aniso.py` 비등방 틀 모형, 축 기울기 안정성 (P7)
- `scripts/` 실행 스크립트 (난수 시드는 스크립트 안에 고정)
- `figures/` 그림 스크립트와 출력
- `data/` 완화된 상태(pickle)
- `tests/` 작은 계에서 P1, P7 을 확인하는 단위 테스트
- `manuscript/` 원고 (아직 없음)

## 재현

스크립트는 `data/` 에서 실행한다 (입출력 파일이 현재 폴더 기준).

```bash
pytest tests/                                   # P1, P7 작은 계 확인 (약 6초)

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
```

`scripts/s3_slow_sweep.py` 는 K 를 천천히 바꾸는 시도이며, DMI 줄무늬 불안정 때문에 스커미온이 유지되지 않는다 (기록용).

`figures/fig6.py` 의 성장률 표는 `s6_aniso.py` 실행 출력에서 옮겨 적은 값이다 (R=24 의 pickle 은 저장되지 않았다).

## 요구 사항

Python 3, numpy, scipy, matplotlib, pytest.

## 라이선스

MIT
