# LED 런: PMT gain

`gain.py`: 데이터셋의 LED 런 전체(run sheet 종류 "LED")로 gain vs HV를 구합니다.
- LED(spe) 런: SPE 피크를 직접 맞춤(pedestal + Poisson 합).
- LED(~10pe), LED(6-38) 런: 광통계법. SPE 상대 폭은 직접 맞춘 값(2000 V 이상)을 씁니다.
- G = k·HV^β를 맞추고 운전 HV에서의 gain을 냅니다.

```bash
analysis/led/gain.py --dataset Y2026A --out DIR           # 추출 + 맞춤 (16 프로세스, 약 20초)
analysis/led/gain.py --dataset Y2026A --out DIR --refit   # DIR/led_charges.json에서 맞춤만
```
출력: `led_charges.json`, `led_gain.json`(결과), `spe_fits.png`, `gain_vs_hv.png`.

Y2026A 결과(2026-11-27): A β 5.96, 1680 V에서 6.15×10⁶ = 0.98 pC. B β 6.18, 1642 V에서 7.10×10⁶ = 1.14 pC. SPE 상대 폭 0.38 / 0.37.

창 설정은 Y2026A LED 설정(`LED_PMT_gain_check.config`: 1008샘플 기록, LED 동기 트리거 FADC ch3, LED 펄스 약 366번 샘플)에 맞춘 것입니다.
다른 데이터셋에 쓰기 전에 확인하세요.

## `dark_hv.py`: LS 전 PMT dark rate vs HV
- LED 런의 LED 앞 구간(샘플 20–330, 약 620 ns)에서 단일 펄스를 세요. 세는 방법은 `analysis/pmt/afterpulse_singles.py`와 같아요(높이 ≥ 5, 8 ADC, 뒤집은 파형으로 노이즈 가짜 제외).
- 운전 HV 근처(기본 1550–1850 V)를 R = k·HV^n으로 맞춰 운전 HV 값을 구해요. ADC 고정 문턱이라 스캔 전체는 거듭제곱 하나로 안 맞아요.
- 세 가지로 세요(`all`, `veto`, `indep`).
  - `all`: 창 안 펄스 전부.
  - `veto`: 다른 PMT에 ±50 ns 안 펄스가 있으면 뺌. 진짜 dark는 두 PMT에 동시에 올 이유가 없어서, 남는 동시 신호(빈 검출기 안 빛, 여러 p.e.)를 걸러요.
  - `indep`: veto에 더해, 같은 PMT 앞 200 ns 안에 펄스가 있으면 뺌(묶음 첫 펄스). 우연 손실은 보정해요. MC dark rate 입력으로 쓰는 값이에요.
- 2026-03 결과(≥ 5 ADC, 운전 HV): `all` A 10.5, B 21.8 kHz → `veto` A 7.1, B 17.9 → `indep` A 5.5, B 13.7 kHz. ≥ 8 ADC는 HV에 너무 가파르고 흩어짐이 20 % 넘어 참고만 해요. `indep`은 앞을 보는 시간에 따라 약 10 % 바뀌어요(창보다 긴 상관은 못 가름).
- 물리 런의 singles(LS 넣은 뒤)는 이보다 10배 넘게 커요.
- 높은 HV(A 약 2150 V 이상, B 2500 V)에서는 런마다 켜졌다 꺼졌다 하는 추가 성분이 있어요. 맞춤 구간에는 넣지 않아요.

```
analysis/led/dark_hv.py --out DIR      # OMP_NUM_THREADS=1 권장, 약 30초
analysis/led/dark_hv.py --out DIR --files mc/*.root   # PRD 형식 파일(renesim MC 등)을 한 표본으로 셈, 맞춤 없음 → DIR/dark_files.json
```

## `threshold_eff.py`: 단일 광전자 세는 효율 vs HV
- LED(spe) HV 스캔(LED 빛 고정)에서 LED 창에 ≥ 문턱 펄스가 있는 기록 비율 → 빈 창의 dark 보정 → 기록당 평균 광전자 수. 가장 높은 HV(기본 2300–2500 V)의 평평한 값 대비 비가 그 HV의 효율이에요.
- 2026-03 결과: 운전 HV ≥ 5 ADC A 0.70(1680 V), B 0.79(1642 V); ≥ 8 ADC A 0.27, B 0.38. 운전 HV 근처 곡선이 가팔라서 ±0.05. 높은 HV에서도 문턱을 못 넘는 작은 펄스가 있으면 실제 효율은 더 낮아요.
- 쓰는 곳: dark rate·singles를 광전자 rate로 바꿀 때, MC SPE 진폭 검사(MC dark hit를 `dark_hv.py --files`로 센 것과 비교).
- SPE를 가우스 하나로 보고 낸 이전 추정(A 0.87, B 0.95)은 너무 높았어요. 높은 HV LED 전하 분포에 SPE 피크 아래 작은 전하 성분(광전자의 약 25–35 %)이 보여요(`doc/commissioning/stage2/laser/`).

```
analysis/led/threshold_eff.py --out DIR      # threshold_eff.json, threshold_eff.png
```
