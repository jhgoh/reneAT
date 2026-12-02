# `analysis/pmt/`: 물리 런으로 재는 PMT 응답

## `afterpulse_singles.py`
- 단일 광전자 배경 rate(singles)와 큰 펄스 뒤 1–30 us afterpulse를 재요.
- singles는 PMT 자체 dark count에 검출기(주로 LS)에서 오는 단일 광자가 더해진 값이에요. dark rate(센서 자체 잡음)가 아니에요. PMT 자체 dark rate는 LS를 넣기 전 데이터(2026-03 LED 런의 LED 앞 구간)로 따로 봐요.
- 표본: SADC만으로 트리거된 기록(EventType 2)의 트리거 앞 창. 내부 PMT와 무관하게 뽑혀서 치우침이 없어요. FADC 트리거 기록은 비교용으로만 그려요(afterpulse로 트리거된 기록이 섞여 부풀어요).
- 노이즈 가짜는 뒤집은 파형에 같은 기준을 적용해 빼요.
- 큰 펄스의 p.e.는 LED gain(`analysis/led/gain.py`, 기본값 A 0.98, B 1.14 pC)으로 계산해요.
- 신호선 문제가 있는 런·구간(PMT A: 3785, 4232 subrun 9–18, 4234–4379)은 넣지 마세요.

```
analysis/pmt/afterpulse_singles.py --runs 4226 4227 4228 4230 4231 --out DIR
```
- 결과: `DIR/afterpulse_singles.json`(문턱별 단일 펄스 rate, afterpulse 확률과 시간 밀도), `DIR/afterpulse_singles.png`
- `OMP_NUM_THREADS=1`로 돌리면 훨씬 빨라요(프로세스마다 BLAS 스레드가 겹치지 않게).

- singles를 광전자 rate로 바꿀 때는 `analysis/led/threshold_eff.py`의 문턱 효율(운전 HV ≥ 5 ADC: A 0.70, B 0.79)로 나눠요.

## `spe_shape.py`: 단일 광전자 평균 모양
- 물리 런 트리거 앞 창의 고립 펄스(높이 5–25 ADC, 짝/홀 기선)를 피크에 맞춰 평균. 피크 기준 −20 ~ +178 ns.
- `--dark-runs`: LS 전 LED 런의 LED 앞 구간 dark 펄스로 같은 것을 만들어 비교(꼬리가 LS 빛인지 가름).
- 2026 결과(4185, 4223, 4230): 40–90 ns에 피크의 약 2 % 꼬리(A 2.5 %, B 1.6 %, +30 ns 뒤 면적 A 9 %, B 6 %). LS 전 dark 펄스도 같음(A 2.2 %, B 1.7 %): PMT·신호선 응답이에요.
- renesim에 준 표(`spe_shape_reneAT_2026-11-29_v2.json`)는 이 스크립트 출력이에요. v1은 피크 선택에 짝/홀 구분 없는 기선을 써서 A에 짝/홀 잡음 가짜가 섞였어요(A 꼬리 2.0 %로 낮게 나옴).

```
analysis/pmt/spe_shape.py --runs 4185 4223 4230 --dark-runs 3596 3614 3645 3646 3647 3648 3649 3650 3651 3652 3741 3742 3743 3745 --out DIR
```

## 아직 없는 것
- late pulse, prepulse: LED 빛의 시간 분포가 넓어서 LED 데이터로는 못 재요. 2025 레이저(`analysis/laser/h2025c.py`)는 PMT A 상한만 줘요.

## `afterpulse_npe.py` (2026-12-02)
- 같은 방법(SADC만 트리거된 기록, 트리거 앞 창, 문턱 5 ADC)으로, 앞의 큰 펄스를 크기(npe)별로 나눠 p.e.당 afterpulse 확률을 봐요.
- 5월(4099, 4185, 4146, 4216, 포화 안 된 큰 펄스), 1–20 µs, p.e.당 확률:

| 앞 펄스 npe | 약 70 | 약 190 | 약 500 | 약 1240 |
|---|---|---|---|---|
| A (%) | 1.9 ± 0.8 | 0.89 ± 0.18 | 0.55 ± 0.07 | 0.52 ± 0.31 |
| B (%) | 8.6 ± 1.5 | 6.8 ± 0.3 | 7.6 ± 0.15 | 7.1 ± 0.8 |

- B는 100–3000 p.e.에서 p.e.당 확률이 거의 일정함(개수가 npe에 비례). 1–5 µs 몫이 0.7 → 1.3–1.4 %로 조금 늘고 5–20 µs 몫은 그대로임.
- A는 B보다 약 10배 작음. npe가 커질수록 p.e.당 확률이 줄어드는 기미가 있음(0.89 → 0.55 %, 약 2σ). 통계가 더 필요함.
- 3000 p.e. 넘는 포화 없는 큰 펄스는 이 표본에 거의 없음.
- 결과: `cache/analysis/pmt/afterpulse_npe_may.json`
