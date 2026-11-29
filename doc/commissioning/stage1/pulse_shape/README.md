# 펄스 모양과 PMT A 반복 펄스 (1단계)

## 무엇을 봤나
- 시기별 펄스 모양: 큰 펄스(20 % 앞 가장자리 정렬), in-situ 단일 광전자, 개별 펄스 모양 지표(`shape.py`, `plots.py`, `indiv.py`).
- 펄스 퍼짐: 정렬한 펄스의 RMS, 백분위 띠, persistence 2D 히스토그램. 높이로 정규화한 것(모양)과 안 한 것(절대 크기)(`persist.py`, `persist_raw.py`).
- PMT A 반복 펄스 간격과 케이블 길이(`cablelen.py`), 전체 런 훑기(`scanall.py`, 결과 `scanall.json`), 2024 시험 런(`early.py`).
- 그 밖: A·B 전하 상관(`abcorr.py`), 트리거 시험(`trigtest.py`).

## 결론
- **PMT A 반복 펄스**: 봉우리가 앞 가장자리 뒤 12–16, 76, 136, 196, 346 ns. 간격 64, 60, 60 ns가 몇 달 동안 일정. PMT 베이스와 헐거운 FADC 입력(DAQ 쪽 동축 커넥터, 현장에서 덜렁거렸다고 함) 사이 반사로 보면 케이블 편도 약 30 ns(RG58류면 약 6 m). 8샘플 시계 잡음(약 1 count, TCB 위상에 고정)과는 다름.
- **문제 런**(PRD 있는 2594개 런, 런마다 가운데 파일, "피크가 20 % 앞 가장자리보다 40 ns 넘게 늦은 펄스 비율" > 0.3): 3785 전체, 4232 subrun 9–18, 4234–4379. B는 모든 기간 정상. 4380–4449는 내부 검출기 펄스 없음. 2024-11-13 런 1003–1013은 다른 모양의 넓고 느린 펄스.
- 펄스 퍼짐: 정규화한 persistence가 모양을 보기에 가장 좋고, 정규화 안 한 것은 문제 기간 A의 넓은 언덕(폭 약 300 ns, 높이 600–1100 ADC)을 보여 줌. 4370은 RMS가 큼(문제 기간).
- in-situ SPE 모양(이 폴더 `shape.py`의 SPE 부분)은 `analysis/pmt/spe_shape.py`로 옮김.

## 그림
- `pulse_spread.png`, `pulse_spread_raw.png`: 런 4232(정상·문제 subrun), 4370의 펄스 퍼짐(정규화 / 안 함)
- `early_runs.png`: 2024-11 시험 런의 느린 펄스
- `pulse_shapes.png`, `spe_shapes.png`: 시기별 평균 펄스, in-situ SPE
- `scanall.json`: 런별 늦은 피크 비율(전체 훑기 결과), `echo_by_run.json`: 런별 반복 펄스 지표

## 이어서
- 문제 런 목록은 데이터 품질 프롬프트 분석(`analysis/quality/`, `doc/dqm_plan.md` 2절)으로 옮길 것.
- 커넥터를 조인 날짜, 케이블 종류·길이는 현장 확인 필요.
