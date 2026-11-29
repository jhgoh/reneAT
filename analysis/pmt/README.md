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

## 아직 없는 것
- late pulse, prepulse: LED 빛의 시간 분포가 넓어서 지금 LED 데이터로는 못 재요. 빠른 광원이 필요해요.
