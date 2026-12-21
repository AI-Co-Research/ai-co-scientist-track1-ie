# 베이스라인 솔버

목표: 모든 제약을 지키는 해를 하나 내는 것. 성능 개선은 이 위에서 한다.
외부 패키지 없이 Python 3.9 이상 표준 라이브러리만 쓴다.

## 공식 벤치마크 (ASK_competition)

출제 측 인스턴스 9 개(`../ASK_competition/`, 저장소에는 넣지 않음)를 푸는 코드는 `ask/` 와 Rust `ask_router` 에 있다.

```bash
cd baseline
(cd router_rs && cargo build --release)
python3 -m ask.validate --all ../ASK_competition            # 기준해 9 개 검증 (모두 위반 0, 목적함수 일치)
python3 -m ask.solve --all ../ASK_competition --out results_ask   # 배정 → 배선 → 검증, 공식 형식으로 저장
python3 -m unittest tests.test_ask_validate                 # 공식 검증기 변이 시험
```

| 파일 | 역할 |
|---|---|
| `ask/load.py` | yaml(표준 라이브러리 파서)·csv 읽기, routing_result.json 읽기/쓰기 |
| `ask/validate.py` | 공식 검증기. 제약 8 종, 간격 7 종(via 포함), 목적함수 |
| `ask/solve.py` | σ 그룹 띠 배정 + 밀도 탐욕 배정, Rust 호출, 폴리라인 변환, 실행 기록 |
| `router_rs/src/bin/ask_router.rs` | 방향 상태 A* (via 간격, 정적 장애물 비트맵), 재정렬, 그룹 길이 재배선 |

기준해 데이터로 확정한 해석: m1 = C4 쪽, 층 길이 비율은 전체 합 기준, via 간격은 닿는 층이 겹칠 때만,
안 고른 C4 후보도 장애물, via 는 자기 단자와도 간격 적용. 근거는 `ask/validate.py` 머리말과 연구계획서 표 Ⅰ-3.

결과 (2026-12-21, macOS 단일 코어, 9 개 합 약 37 초): 9 개 모두 제약 충족, 기준해 대비 목적함수
small −32.1 / −61.3 / −44.3 %, medium −40.9 / −49.3 / −53.8 %, large −37.0 / −32.9 / −42.8 %.
남은 위험: via 적층(같은 XY 연속 via) 사용이 많다. 출제 측 판정이 다르면 적층 금지 모드가 필요하다.

## 합성 인스턴스 베이스라인

### 실행

```bash
cd baseline
python3 instance.py --all --out instances        # 합성 인스턴스 9 개 (규모별 3 개, 결정적 시드)
(cd router_rs && cargo build --release)          # 배선 Rust 워커 빌드 (처음 한 번)
python3 run.py instances/*.json                 # 배정 → 배선 → 검증, results/ 에 해와 runs.jsonl
python3 validator.py instances/small_1.json results/small_1.sol.json   # 해 단독 검증
python3 -m unittest discover -s tests -v          # 검증기 변이 시험 + Python/Rust 동일성 시험

# Python 기준 구현으로 배선 (작은 인스턴스 대조용, large 는 15 분 넘게 걸린다)
python3 run.py instances/small_*.json --engine py
```

`results/runs.jsonl` 에는 실행마다 솔버 이름, 목적함수, 위반 수, 시간이 한 줄씩 쌓인다 (AI 활용보고서·실행 기록용).

## 구성

| 파일 | 하는 일 | 제안서 대응 |
|---|---|---|
| `instance.py` | 임시 입력 형식, 합성 인스턴스 생성 | 아이디어 5 최소판 |
| `validator.py` | 제약 8 종 검사, 목적함수(길이 + w·bend) 계산 | 아이디어 1 |
| `assign.py` | 그룹 인지 탐욕 C4 배정 + 밀도 창 검사 | 아이디어 3 출발점 |
| `router.py` | 방향 상태 A*, 순차 배선과 실패 net 재정렬, 그룹 길이 재배선 | 아이디어 2·7 1단계 |
| `run.py` | 전체 실행과 기록 | 아이디어 10 |
| `geom.py` | 방향, 45° 판정, 선분 거리 (검증기와 솔버가 공유하는 유일한 코드) | |
| `router_rs/` | `router.py` 의 배선 전체를 옮긴 Rust 워커. stdin/stdout JSON | |

### 핵심 아이디어

- **탐색 상태 = (x, y, 층, 진입 방향, 목표 길이 도달 여부).** 같은 층에서 0°·±45° 전환만 허용하고 방향이 바뀌면 bend 가중치를 더한다. via 는 위로만, 비용 0.
- **층 비율과 그룹 길이를 한 장치로 처리한다.** "층 길이 ≤ ρ·T*" 와 "총 길이 ≥ T*" 를 함께 걸면 층 비율 제약이 보장되고, T* 를 그룹 목표로 주면 같은 탐색이 45° 우회로 길이를 맞춘다.
- **그룹 인지 배정.** 거리만으로 한 번 배정해 그룹별 최대 거리 D 를 구하고, (1−δ′)·D 보다 짧은 배정에 벌점을 주어 다시 배정한다. 길이 매칭을 우회 대신 배정으로 먼저 해결한다.
- **검증기 독립성.** 간격 검사를 솔버는 격자 버킷, 검증기는 x 정렬 스윕으로 따로 구현했다.

## 임시 해석 (공식 확인 전)

| 쟁점 | 적용한 해석 |
|---|---|
| 최소 간격 | 중심 거리 ≥ 반지름 합 + 최소 간격 (엄격), 같은 값은 허용 |
| 층 길이 비율 | net 마다 검사 (설계 전체 합보다 엄격) |
| 그룹 상대 편차 분모 | 최대 길이 기준과 평균 기준을 모두 만족 |
| bend | 같은 층 방향 전환 1 회 = 1, via 에서 방향 초기화 |
| 같은 층 대각선 X 자 교차 | 거리 0 으로 보아 위반 |
| via 연속 쌓기 | 허용 (층 안 길이 0) |

공식 입출력 형식이 나오면 `instance.load()` 와 해 저장 형식만 바꾼다.

## 현재 결과

`python3 run.py instances/*.json` (기본 엔진 rust) (macOS 10코어, 2026-12-21). 합성 인스턴스 기준이다.

| 인스턴스 | 유효 | 배선 net | 목적함수 | 시간(s) | 남은 위반 |
|---|---|---|---|---|---|
| small_1 | O | 12/12 | 105.91 | 0.01 | - |
| small_2 | O | 12/12 | 61.11 | 0.00 | - |
| small_3 | O | 12/12 | 90.34 | 0.00 | - |
| medium_1 | X | 36/36 | 432.18 | 0.23 | 그룹 길이 4 |
| medium_2 | X | 36/36 | 445.52 | 0.51 | 그룹 길이 5 |
| medium_3 | X | 35/36 | 366.62 | 0.85 | 미배선 1, 그룹 길이 3 |
| large_1 | X | 75/80 | 1085.25 | 9.81 | 미배선 5, 그룹 길이 5 |
| large_2 | X | 76/80 | 1048.70 | 11.26 | 미배선 4, 그룹 길이 7 |
| large_3 | X | 78/80 | 973.23 | 5.85 | 미배선 2, 그룹 길이 4 |

- Python 엔진은 같은 해를 내지만 medium 에서 27~36 배 느리고 large_1 은 15 분 안에 끝나지 않았다.
- medium·large 의 남은 위반은 순차 배선의 한계다: 먼저 배선한 net 이 자리를 차지해 뒤의 net 이 우회할 공간이 없다.

## 다음 단계

1. 혼잡 협상(PathFinder): 순차 배선 대신 겹침을 허용하고 비용을 올려 반복 재배선 → medium·large 의 그룹 길이 위반 해소.
2. PathFinder 를 Rust 워커에 먼저 넣고, Python `router.py` 는 동일성 확인용 기준 구현으로 둔다.
3. 하한(팔각 거리 합)과 비교한 최적성 갭 보고.
