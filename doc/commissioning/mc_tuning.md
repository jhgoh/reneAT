# renesim 튜닝에 쓸 측정 목록 (2026-12-02)

역할: 튜닝은 renesim이 함. reneAT는 튜닝에 쓸 데이터 측정(관측량, 표본, 절차)을 제공함. 아래 손잡이 표는 어떤 측정이 어디에 민감한지 보려는 참고용.

목적: PMT 효율 말고도 반사율, 감쇠, 산란, kB 같은 광학·물질 성질을 데이터로 맞출 수 있는지 가능성을 봄. 바꿀지 말지는 정해진 규칙이 아니라 근거로 정함.
- 지금 데이터의 h(a)(에너지가 정해진 선의 G 봉우리를 a = (N_B − N_A)/S에 따라 본 것)가 MC보다 얕음(c2 데이터 1.0–1.3, MC 1.7–2.3, `stage3/energy` README). 효율만으로는 못 맞춤.
- 방식: 손잡이 하나로 불일치 하나를 덮지 않음. 손잡이마다 물리적 범위를 정해 스캔하고, 여러 관측량에 같이 맞춰서 겹치는 효과(degeneracy)가 드러나게 함.
- renesim 저장소 변경은 renesim 채팅으로. 스캔 변형은 생산 src를 복사해 바꿈(`mc_prod/reneAT_uvtest_2026-12-02`처럼).

## 손잡이 (renesim rat4.4.x, `gdls_reno` + `optics_realistic2026` + `pmt_realistic`)

| 손잡이 | 위치 | 지금 값과 출처 | 주로 움직이는 것 |
|---|---|---|---|
| 섬광 광량 | `OPTICS[GdLS_RENO/LS_RENE].LIGHT_YIELD` | 8739/MeV, S.Y. Kim 유효값(GdLS = LS) | 절대 p.e.(효율·반사율과 엮임) |
| kB | `SCINTMOD` | Park 2013(GdLS 0.124, LS 0.117 mm/MeV) | 비선형성(Cs137…n-Gd), 알파 quenching |
| 체렌코프 | Geant4 기본 | 켜짐 | 비선형성 |
| GdLS 흡수 길이 | `GdLS_RENO.ABSLENGTH` | GdLS_RENE 값(430 nm 5.4 m) | h(a) 깊이, a 대 x 기울기 |
| GdLS 산란 비율 | `OPSCATFRAC` | 표 값 | h(a), 시간 분포 |
| 재방출 확률·발광 스펙트럼 | `REEMISSION_PROB`, `SCINTILLATION` | RENO | UV, 체렌코프 몫 |
| 감마 캐처 LS 흡수·산란 | `LS_RENE.*` | WJ Lee 흡수 길이 | 끝 쪽, 바깥 감마 |
| 아크릴 흡수·굴절 | `acrylic_RENE` | UVT 가정, 2026 표적 투과는 미측정 | 끝판 투과 |
| 테플론 반사율 | `ptfe_SEJONG_250122(_dark)` `REFLECTIVITY` | 측정값 × 0.993(사진 추정) | 절대 p.e., h(a) |
| 테플론 반사 방식 | `finish ground`, `glisur polish 0.01` | 확산에 가까움 | h(a)(빛 안내), 시간 |
| PMT 효율 A·B | `PMT[r12860_A/B]` efficiency | 시기별 튜닝(4월, 5월) | 절대 p.e., a 이동 |
| PMT 광음극 QE·각도 응답 | `photocathode_r12860`, PMT 모델 | Hamamatsu 곡선 | h(a), 스펙트럼 |
| PMT 주변 열린 고리, mu-metal 반사 | `rene.geo`, `aluminum` 표면 | 설계·사진 | 절대 p.e., h(a) 끝 |
| 전자회로(SPE 폭, 펄스, B 압축) | `pmt_response`, `DAQ` | 측정 SPE, B 압축 없음 | 분해능, 높은 에너지 |

## 관측량

| 관측량 | 표본 | 상태 | 주로 잡는 손잡이 |
|---|---|---|---|
| 가운데 선원 p.e./MeV(A, B 따로) | Cs137, Ge68, Zn65, Na22, Co60, Th232 | 있음 | 효율 × 광량 × 반사율(한 조합) |
| 비선형성(봉우리 비) | 위 선원 + n-H, n-Gd | 있음 | kB, 체렌코프 |
| ε_B/ε_A(가운데 a) | 가운데 선원 | 있음, 런별 ±4 % 흩어짐(미해결) | PMT 효율 비 |
| h(a) | n-H, n-Gd(Cf252 4231, AmBe 4223) | 있음 | 흡수, 산란, 반사 방식, 각도 응답 |
| A·B 펄스 시각 차 대 a | 같은 표본 | ntuple에 있음(Peak, 샘플 단위로 거침) | a 대 x(비행시간), 굴절률 |
| 펄스 꼬리 Rtail | 모든 표본 | 있음 | 반사(경로 길이), 섬광 시간 상수 |
| 분해능 대 에너지 | 가운데 선원 | 있음 | 광량, SPE 폭, 위치 퍼짐 |
| 균일 단일 에너지 사건 | Bi-Po(Bi214–Po214 164 µs, Bi212–Po212 0.3 µs) 알파 | 확인 필요(라돈) | 균일 사건의 h(a), 알파 kB |
| 바깥 감마 2.6 MeV | 배경 런 | 있음, 끝 쪽 통계 부족 | 끝 쪽 h(a), 감마 캐처 |
| 위치를 아는 선원 | 앞으로 받을 선원 런 | 계획 | h(x)와 a(x)를 나눔 |

## 순서

1. **표본이 같은 MC**: 데이터와 사건 분포가 같아야 h(a)를 비교할 수 있음. 가운데 Cf252 MC(`mac/source_cf252_commissioning.mac`가 있지만 PRD·DAQ·`optics_realistic2026`·`pmt_realistic` 없이 outroot로 씀 → 생산용으로 맞추기), AmBe, Bi-Po.
2. **민감도 행렬**: 손잡이를 하나씩 범위 끝까지 바꾼 MC(선원 몇 개 + Cf252 + 균일 전자)로 각 관측량의 변화를 표로 만듦. 어떤 손잡이들이 겹치는지 봄.
3. **맞춤**: 겹치지 않는 조합만 데이터로 정함(χ² 또는 단계별). 나머지는 계통오차.
4. **검증**: 맞춤에 안 쓴 관측량(분해능, Rtail, 위치를 아는 선원 런)으로 확인.

## 정해야 할 것
- 각 손잡이의 물리적 범위(측정값 ± 불확도, 제조사 자료).
- 앞으로 받을 선원 런 위치(x를 바꿔 놓을 수 있는지).
- 데이터 품질: 신호 창 안의 여러 펄스와 잡음(파형 확인), 런별 A gain.
