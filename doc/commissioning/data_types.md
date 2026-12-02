# 데이터 종류별로 볼 수 있는 것 (초안, 2026-12-02)

커미셔닝 단계 순서는 아직 정하지 않음. 이해해 가면서 정리하는 기록임.
- 지금 이슈 #6(`doc/commissioning_issue.md`)의 1단계(전자회로·DAQ)와 2단계(PMT)는 합칠 수도 있음.
- 순서에 대한 생각: Q(전하 창) 정의는 펄스 모양과 readout response을 안 다음에 해야 함. 이유:
  - 꼬리 창 시각 문제(가장자리 기준 Rtail)
  - 기준선 처짐과 겹치는 창
  - 현장 SPE 전하 창 보정
  - 1 µs 안쪽 afterpulse와 늦은 빛 구분
- 데이터셋 구성은 run sheet 기준. 시트에 "?"로 적힌 것은 그대로 둠.

## 종류

| 종류 | 데이터 | 구성 |
|---|---|---|
| ex-situ | 제조사, 벤치, 문헌 | Hamamatsu QE·gain, PTEP 벤치 afterpulse, PTFE 반사율(SEJONG), 흡수 길이(WJ Lee), kB(Park 2013), 광량(S.Y. Kim) |
| dry run, LED | Y2026A(2026-03, 영광), H2025C(황칠) | 표적 없음?, LS 없음? |
| dry run, laser | H2025A(황칠), Y2024D 일부 | 설치·측정 조건 관리가 어려웠던 데이터 |
| LS only | H2025D(황칠, LS 채움, 표적 없음), 듀란병 선원(H2025B, Y2024A) | Gd 없음 |
| GdLS | Y2026B(3785–, 영광) | GdLS 표적 + LS 감마 캐처, 선원은 가운데 z 스캔만 |
| 그 밖 | V2024A, V2025A(veto 시험), 배경 런 | 장소(황칠 ≈ 개활지, 영광 = 터널)와 표적 시기(2024 UV 차단 대 2026)도 따로 나눔 |

## 종류마다 잘 보이는 것
- **ex-situ**
  - 검출기와 무관한 기준값과 그 범위.
  - MC 손잡이의 물리적 범위를 여기서 잡음(`mc_tuning.md`).
- **dry run(LED, laser)**
  - 빛 없이 보는 회로: pedestal, 노이즈, 문턱.
  - SPE와 gain(HV 스캔), PMT 자체 dark rate, A·B 동시 회로 잡음.
  - laser는 빠른 빛이라 시간 응답, late pulse, 큰 신호 선형성을 볼 수 있음.
  - 한계: LED 빛이 느려서(상승 약 30 ns, 꼬리 약 200 ns) late pulse와 구분이 안 됨. laser 셋업이 2026과 다름(2025 압축 참고값은 철회).
- **LS only**
  - Gd 없는 섬광 펄스 모양, 광량, kB, 감쇠.
  - 위치 스캔(황칠은 선원 종류와 위치가 많음).
  - n-Gd 없음.
- **GdLS**
  - 실제 운전 조건의 펄스 모양과 readout response: 큰 신호, 기준선 처짐과 출렁임, B 압축.
  - 실제 계수율에서의 singles와 afterpulse.
  - 에너지 척도, n-H, n-Gd, 양성자 PSD, h(a).
  - 한계: x 방향 위치 스캔 없음. LED를 (Gd)LS에 넣을 수 없어서 gain은 현장 SPE로만 봄.

## 같은 양을 여러 종류로 보기(교차 확인)

| 양 | 종류 A | 종류 B | 상태 |
|---|---|---|---|
| gain | LED(dry) | 현장 SPE(GdLS) | A는 맞음, B는 10 % 차이(원인 미상) |
| 큰 신호 선형성 | laser(2025) | 선원 런 B 압축(2026) | laser 값 철회, 2026 곡선은 `stage3/linearity` |
| 펄스 꼬리 | LS only | GdLS | 아직 안 봄. Gd 넣은 뒤 바뀌는지 |
| dark rate | dry(PMT 자체) | GdLS singles(검출기 빛 포함) | 따로 넘김(`mc_inputs.md`) |
| readout response(처짐, 반사) | dry(LED, laser) | GdLS 큰 펄스 | GdLS만 봄(`stage1/readout`) |

## 정할 것
- 단계 구성과 순서(위 생각을 바탕으로).
- 데이터셋 구성의 "?" 확인(Y2026A 표적·LS 유무, H2025C 차폐).
- LS only(H2025D)와 GdLS(Y2026B)를 비교할 때 장소와 표적 시기가 다르다는 것을 어떻게 다룰지.
