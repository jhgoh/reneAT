# 프롬프트 분석 `analysis/`

런 종류와 세팅마다 보는 변수가 다르고, 그 결과로 결론을 내려 정식 세팅이나 보정값을 정하는 분석을 모아 둡니다.
모든 런에 똑같이 만드는 그림은 DQM(`python/dqm.py`)에 두고, 여기에는 넣지 않습니다. 구분은 `doc/dqm_plan.md` 2절을 따릅니다.

| 디렉토리 | 런 | 정하는 것 | 상태 |
|---|---|---|---|
| `led/` | LED(HV 스캔, SPE 런) | PMT gain, 운전 HV gain, LS 전 PMT dark rate vs HV, 단일 광전자 세는 효율 | `gain.py`, `dark_hv.py`, `threshold_eff.py` |
| `pmt/` | 물리 런(소스 없음) | 단일 광전자 배경 rate(singles), afterpulse 1–20 us, SPE 평균 모양 | `afterpulse_singles.py`, `spe_shape.py` |
| `source/` | 선원 런 | 에너지 척도, 분해능, 위치 응답 | 3–5단계에서 추가 |
| `veto/` | veto 테스트 런 | 패널 효율·문턱, 채널 맵 | 8단계에서 추가 |
| `laser/` | 레이저 런(2025) | 참고·교차 확인: PMT A SPE vs HV, late pulse 상한, 문턱 효율, 큰 신호 압축, A−B 시간 폭 | `h2025c.py`, `h2025a.py` |

## 규칙
- 펄스 찾기, 짝/홀 기선, 앞 가장자리 시간, 고립 SPE 고르기는 `python/pulse.py`를 씁니다(분석마다 따로 만들지 않음).
- 한 번 보고 끝나는 조사는 `doc/commissioning/stage<N>/`에 둡니다(`doc/commissioning/README.md`).
- renesim에 넘기는 값은 `doc/mc_inputs.md`에 모읍니다.
- `source reneAT/setup.sh` 뒤에 실행합니다(`python/`의 `prd`, `runsheet`, `qsum` 등을 씀).
- 런 목록은 run sheet(`runsheet.RunSheet`)의 데이터셋과 종류로 고르고, 창 설정과 런 목록은 인자로 받습니다.
- 출력 디렉토리는 `--out`으로 받습니다. 결론 숫자는 `<out>/*.json`으로 남겨서 DQM과 MC(renesim)가 기준값으로 읽을 수 있게 합니다.
- 결과는 이슈 #6(커미셔닝)의 해당 항목에 적습니다.
