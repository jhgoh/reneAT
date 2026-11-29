# renesim으로 넘긴 측정값

reneAT에서 재서 renesim(MC)에 넘긴 값을 한곳에 모읍니다. 값이 바뀌면 이 표를 고치고 이력에 남깁니다.
- 인계 파일은 `~/work/RENE/handoff_renesim_*.md`(reneAT → renesim), `handoff_reneAT_*.md`(renesim → reneAT)입니다.
- 커밋은 reneAT 커밋입니다. 결과 json은 `cache/analysis/<디렉토리>/<스크립트>/`(gitignore)에 있습니다.
- 운전 HV: A 1680 V, B 1642 V. 문턱은 펄스 높이(짝/홀 기선 위) ADC.

## 지금 값

| 항목 | 값 | 정의·스크립트 | 상태 |
|---|---|---|---|
| SPE 평균 전하(gain) | A 0.98, B 1.14 pC | LED HV 스캔, `analysis/led/gain.py`. 광전자당 평균 전하(작은 전하 성분 포함) | 넘김. renesim은 charge_scale 1.12 pC 사용 |
| 단일 광전자 세는 효율(≥ 5 ADC) | A 0.70, B 0.79 (≥ 8 ADC: 0.27, 0.38) | LED(spe) HV 스캔 평평한 값 대비, `analysis/led/threshold_eff.py` (309ba21) | 넘김(`handoff_renesim_threshold_2026-11-29.md`). MC 검사용: renesim MC 효율 A 0.70, B 0.75 |
| PMT 독립 dark rate, 센 값(≥ 5 ADC) | A 5.5, B 13.7 kHz (≥ 8 ADC: 2.2, 6.8) | LS 전 LED 런 LED 앞 구간, A·B veto ±50 ns + 묶음 첫 펄스 200 ns, `analysis/led/dark_hv.py` (f4857b3) | 넘김. MC 출력을 같은 코드(`--files`)로 세어 맞춤 |
| PMT dark rate, 광전자 rate(MC 입력) | A 7.9, B 17.3 kHz (데이터 효율로 나눔) | 위 두 줄 | renesim #128은 MC 세기로 A 7.9, B 18.4 kHz. B는 MC SPE 높이가 조금 낮을 가능성(≥ 8/≥ 5 비 MC 0.43, 데이터 0.48–0.50) |
| singles(LS 뒤 단일 광전자 배경), 센 값(≥ 5 ADC) | 2026-04 A 128, B 214; 05 A 163, B 266; 06 A 207, B 348 kHz | SADC 트리거 기록 트리거 앞 창, `analysis/pmt/afterpulse_singles.py` | 넘김. 배경을 모사하지 않는 MC의 런별 무작위 hit. 광전자 rate는 효율로 나눔(06: A 약 295, B 약 440) |
| afterpulse 1–20 us | A 0.6–0.74, B 5.8–7.1 %/p.e.; 봉우리 A 약 2, 13 us, B 약 4–5, 14 us; 0.3–1 us ≤ 0.05 % | 큰 펄스 뒤, `analysis/pmt/afterpulse_singles.py` | 요약만 넘김. 시간 분포는 json. MC 입력 형식(PMTINFO afterpulse) 정리 전 |
| SPE 평균 모양 | 피크 기준 −20 ~ +178 ns, 2 ns 표. 40–90 ns 꼬리 A 2.5 %, B 1.6 % | in-situ 고립 펄스, `analysis/pmt/spe_shape.py` | v1 넘김(A에 짝/홀 잡음 가짜 섞임: FWHM 10 ns, 꼬리 2.0 %) → v2(`~/work/RENE/spe_shape_reneAT_2026-11-29_v2.json`, A FWHM 14 ns) 인계 문서 작성(`handoff_renesim_spe_v2_2026-11-29.md`) |
| late pulse | renesim 기본값 1 %, 100 ns(PTEP 벤치 값), σ 5 ns는 가정값 | — | reneAT 참고: 2025 레이저 PMT A 1700 V에서 85–115 ns 대략 0.2 % 이하(`analysis/laser/h2025c.py`, 상한) |
| A−B 시간차 폭(참고) | 1 p.e. 2.7, 10 p.e. 0.9, 70 p.e. 0.2, ≥ 400 p.e. 0.09 ns | 2025 레이저, `analysis/laser/h2025a.py` | 넘김(참고) |
| 큰 신호 압축(2025 레이저, 철회) | A 측정/기대 13k 0.98, 23k 0.90, 41k 0.77, 66k 0.65 ADC×샘플 | 2025 레이저, 모니터 대비, `analysis/laser/h2025a.py` | 넘김(참고) → **2026 기준으로 쓰지 않음**(2026 A는 높이 2700까지 거의 그대로, `handoff_renesim_linearity_2026-11-30.md`) |
| 2026 큰 신호 압축 | B 높이 약 2300 ADC부터: B FWHM 49 → 61–64 ns, 높이/전하 −15 %, Q_B/Q_A −8 %(N 3600–4500 p.e.). A는 FWHM 48 → 51 ns. Th232 2.6 MeV까지 약 2 % 안 | 선원 런 펄스 모양, `doc/commissioning/stage3/linearity/` (8ba2a8a) | 넘김(확인, `handoff_renesim_linearity_2026-11-30.md`; renesim도 4230에서 같은 것 봄). 보정 곡선 전 |

## 아직 없는 것
- 묶음(상관) dark 펄스의 확률·시간 분포
- prepulse, 1 us 안 afterpulse(2026 셋업)
- 2026 B 큰 신호 압축의 보정 곡선(높이별 손실)
- 런별 조건값(짝/홀 offset, 8샘플 패턴, F_Pedestal과 실효 문턱, 노이즈): 9단계 표
- A·B 동시 빛(LS 전 약 2–5 kHz): PMT 값이 아니라 검출기 배경

## 이력
| 날짜 | 바뀐 것 | 인계 |
|---|---|---|
| 2026-11-29 | "dark rate A 170–230, B 300–480 kHz" 철회: 돌출도 기준(가짜 많음) + LS 뒤 데이터. LS 뒤 값은 singles로 다시 잼 | `handoff_renesim_reply` → `handoff_renesim_darkrate` |
| 2026-11-29 | "late pulse 1 %는 측정값 아님" 철회: PTEP 벤치 값, σ만 가정값 | `handoff_renesim_laser` |
| 2026-11-29 | dark MC 입력 A 6.3, B 14.4 → A 7.9, B 17–18 kHz: 문턱 효율을 SPE 가우스 가정(0.87, 0.95)에서 측정(0.70, 0.79)으로 | `handoff_renesim_darkrate` → `handoff_reneAT_laser_reply`, `handoff_renesim_threshold` |
| 2026-11-29 | SPE 꼬리: renesim "0.2 % 이하"는 기선 잡는 법 문제로 renesim이 철회. 약 2 %, LS 빛 아님 | `handoff_renesim_laser`, `handoff_reneAT_laser_reply` |
| 2026-11-29 | SPE 모양 표 v1 → v2(피크 선택에 짝/홀 기선). A FWHM 10 → 14 ns, 꼬리 2.0 → 2.5 %, B 그대로 | `handoff_renesim_spe_v2` |
| 2026-11-30 | 2025 레이저 큰 신호 압축(A 23k ADC×샘플 0.90 등)을 2026 기준에서 뺌: 2026 선원 런에서 A는 높이 2700까지 거의 그대로, 눌리는 것은 B(높이 약 2300부터). 압축은 전하가 아니라 높이로 판단 | `handoff_renesim_linearity_2026-11-30.md` |
