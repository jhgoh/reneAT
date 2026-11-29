# LS 전 LED HV 스캔: dark 펄스 (2단계)

데이터: Y2026A LED 런 151개(2026-03, LS 넣기 전, HV 1500–2500 V). 기록 1008샘플, LED 펄스 약 366번 샘플, LED 동기 트리거.
값을 내는 분석은 `analysis/led/dark_hv.py`(dark rate), `analysis/led/threshold_eff.py`(문턱 효율)로 옮겼습니다.

## 무엇을 봤나
- LED 앞 구간 dark rate vs HV, 거듭제곱 맞춤 범위(`darkhv.py`), 두 성분(`twostate.py`, `dark_series.py`).
- LED 구간 [330, 560)만 빼고 기록 전체: 파일별 rate와 시각, 전하, 기록 안 위치, 다중도, 같은 기록 안 펄스 간격, 평균 모양, A·B 동시(`scan.py`, `plot1.py`, `plot2.py`, `coin.py`).
- 독립 dark rate: A·B veto와 묶음 첫 펄스(`indep.py`, `indep_fit.py`).
- LED 빛 시간 분포, LED 뒤 afterpulse(`ledtime.py`, `ledzoom.py`, `ledap.py`).
- 물리 런 시험: in-situ afterpulse(`insitu_ap.py`), 돌출도 대 높이 기준(`darkcmp.py`), LS 전후(`prels.py`), 13일 런의 하루 변화(`daynight.py`).

## 결론
- **두 성분**: (1) HV 따라 매끄럽게 느는 기본 성분, (2) 높은 HV(A 약 2150 V 이상, B 2500 V)에서 런마다 켜졌다 꺼지는 추가 성분. 추가 성분은 A·B 동시가 아니고(PMT 하나 안), LED와 무관하게 기록 전체에 고르게 있음. 전하가 그 HV의 SPE보다 훨씬 작음(문턱 바로 위 약 60 ADC×샘플에 몰려 보이는 것은 문턱이 자른 모양, `../laser/` 작은 전하 성분 참고).
- **묶음 dark 펄스**: 기록 하나에 2개 이상인 경우가 Poisson의 A 20–23배, B 약 10배(1600–2000 V). 같은 기록 안 간격은 50 ns 안쪽이 많고 약 800 ns까지 꼬리.
- **A·B 동시 빛**(우연 일치 뺀 뒤): 1600 V 1.6–1.9 kHz, 2000 V 약 3, 2500 V 약 5 kHz. 시간차 ±60 ns로 넓고 전하가 여러 p.e.(1600 V A 3–4, B 약 5 p.e.)이며 gain 따라 커짐. 회로 공통 잡음이 아니라 빈 검출기에서 두 PMT가 같이 본 빛. 출처 모름.
- **독립 dark rate**(운전 HV, ≥ 5 ADC): all A 10.5, B 21.8 → A·B veto ±50 ns A 7.1, B 17.9 → 묶음 첫 펄스 200 ns 더해 A 5.5, B 13.7 kHz. veto는 ±100 ns로 넓혀도 그대로. 묶음 첫 펄스는 앞을 보는 시간 따라 천천히 줄어 약 10 % 불확실(A: 50 ns 6.4 → 400 ns 5.2 kHz).
- **LED 런의 한계**: LED 빛 시간 분포가 넓어서(상승 약 30 ns, 꼬리 약 200 ns, A·B 같은 모양) late pulse·prepulse를 못 잼. 0.25–1.3 us afterpulse는 B 0.1–0.2 %/p.e., A 0.05 % 이하(상한). B는 밝은 LED·높은 HV에서 LED 뒤 afterpulse가 늘어남(그래서 dark rate는 LED 앞 구간만 씀).
- 같은 HV 안에서 rate가 천천히 오르는 경향(HV 바꾼 뒤 안정되는 시간일 수 있음).
- 물리 런: 돌출도 기준은 가짜가 많아 틀림(앞선 "dark rate 170–480 kHz"는 이것). 높이 기준으로 다시 잰 것이 `analysis/pmt/afterpulse_singles.py`. 4099(13일) singles는 ±2 %로 일정, 하루 변화 1 % 이하.

## 그림
- `rate_time.png`: 파일별 dark rate와 A·B 동시 초과분 vs 시각(HV 색)
- `props.png`: 대표 런의 전하, 위치, 다중도, 펄스 간격, 평균 모양
- `indep.png`: all / veto / 묶음 첫 펄스 / 둘 다 vs HV
- `dark_series.png`: 두 성분(LED 설정별 계열)
- `ledtime.png`, `ledzoom.png`: LED 빛 시간 분포
- `insitu_ap.png`, `daynight_4099.png`: 물리 런 afterpulse 시험, 13일 런 안정성

## 이어서
- 묶음 펄스의 확률·시간 분포를 MC 입력 형식으로 정리(afterpulse 모델).
- A·B 동시 빛의 출처(7단계 배경).
