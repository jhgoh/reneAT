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
- 2026-03 결과(≥ 5 ADC): A 11.1 kHz(1680 V), B 21.8 kHz(1642 V). 물리 런의 singles(LS 넣은 뒤)는 이보다 10배 넘게 커요.
- 높은 HV(A 약 2150 V 이상, B 2500 V)에서는 런마다 켜졌다 꺼졌다 하는 추가 성분이 있어요. 맞춤 구간에는 넣지 않아요.

```
analysis/led/dark_hv.py --out DIR      # OMP_NUM_THREADS=1 권장, 약 30초
```
