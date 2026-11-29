# `analysis/pmt/`: 물리 런으로 재는 PMT 응답

## `afterpulse_dark.py`
- 단일 펄스 rate(PMT dark + LS에서 오는 단일 광자)와 큰 펄스 뒤 1–30 us afterpulse를 재요.
- 표본: SADC만으로 트리거된 기록(EventType 2)의 트리거 앞 창. 내부 PMT와 무관하게 뽑혀서 치우침이 없어요. FADC 트리거 기록은 비교용으로만 그려요(afterpulse로 트리거된 기록이 섞여 부풀어요).
- 노이즈 가짜는 뒤집은 파형에 같은 기준을 적용해 빼요.
- 큰 펄스의 p.e.는 LED gain(`analysis/led/gain.py`, 기본값 A 0.98, B 1.14 pC)으로 계산해요.
- 신호선 문제가 있는 런·구간(PMT A: 3785, 4232 subrun 9–18, 4234–4379)은 넣지 마세요.

```
analysis/pmt/afterpulse_dark.py --runs 4226 4227 4228 4230 4231 --out DIR
```
- 결과: `DIR/afterpulse_dark.json`(문턱별 단일 펄스 rate, afterpulse 확률과 시간 밀도), `DIR/afterpulse_dark.png`
- `OMP_NUM_THREADS=1`로 돌리면 훨씬 빨라요(프로세스마다 BLAS 스레드가 겹치지 않게).

## 아직 없는 것
- late pulse, prepulse: LED 빛의 시간 분포가 넓어서 지금 LED 데이터로는 못 재요. 빠른 광원이 필요해요.
