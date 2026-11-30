# 커미셔닝 조사 기록

값을 정하는 분석은 `analysis/`에, 이해하려고 한 번 본 조사는 여기에 둡니다(구분: 결과 숫자를 DQM, renesim, 이슈 표가 쓰면 `analysis/`).
- 단계 번호는 이슈 #6(본문 사본 `doc/commissioning_issue.md`)의 단계와 같습니다.
- 폴더마다 `README.md`에 무엇을 왜 봤는지, 결론, 그림을 적습니다.
- 스크립트는 조사할 때 돌린 그대로입니다(정리·유지보수 안 함). 같은 폴더의 다른 스크립트나 그 출력(json)을 읽는 것이 있어서 그대로 다시 돌리려면 경로를 맞춰야 합니다. 다시 쓸 부분은 `python/pulse.py`와 `analysis/`로 옮겼습니다.
- 그림은 결론을 보여 주는 대표 그림만 넣습니다. 큰 출력(json)은 넣지 않습니다.

| 폴더 | 내용 |
|---|---|
| `stage1/pulse_shape/` | 펄스 모양과 퍼짐, PMT A 반복 펄스(신호선 반사), 전체 런 훑기 |
| `stage2/led_scan/` | LS 전 LED HV 스캔: dark 펄스 성분, A·B 동시 빛, 묶음 펄스, 독립 dark rate; 물리 런 afterpulse·singles 시험 |
| `stage2/laser/` | 레이저 런(H2025A, H2025C): 광원 상태, SPE, 시간, late pulse, 비선형, 펄스 꼬리 출처, 문턱 효율 |
| `stage3/linearity/` | 2026 선원 런 큰 신호 비선형(B 압축), 한쪽 PMT 근처 빛 |
| `stage3/energy/` | 에너지 스케일 첫 조사: 깊이 스캔, 가운데 선원 피크, 기하평균 위치 보정(n-H) |
| `stage3/gain/` | LS 뒤 in-situ SPE 전하: 4–6월 안정, B gain 그대로, A 약 5 % 낮음(문턱 의존 ±3–5 %) |
