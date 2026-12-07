"""Generate the internal R1 report from both retained sessions."""
from pathlib import Path
import json

D=Path(__file__).resolve().parent;R=D.parents[1]
cloud=json.loads((D/'summary.json').read_text())
local=json.loads((D/'local_output_session/summary.json').read_text())
plan=json.loads((D/'local_output_session/timing_plan.json').read_text())
audit=json.loads((R/'evidence/public_gas_timing_control/results_local.json').read_text())
hardware=json.loads((D/'hardware.json').read_text())
def interval(v):return f"{v['median']:.3f} [{v['q1']:.3f}, {v['q3']:.3f}]"
def timeinterval(v):return f"{v['median']:.4f} [{v['q1']:.4f}, {v['q3']:.4f}]"
def label(r):return 'MOC' if r['method']=='moc' else ('PRC, 관별 조건' if '_local_' in r['name'] else 'PRC, 전역 조건')
rows='\n'.join(f"| {r['fluid'].upper()} | {label(r)} | {r['dt']:.6g} | {r['steps']} | {r['global_initial_pct']:.4f} | {r['worst_pipe_initial_pct']:.4f} | {r['pressure_rms_pct']:.3f} / {r['pressure_max_pct']:.3f} |" for r in local['rows'])
times='\n'.join(f"| {r['fluid'].upper()} | {label(r)} | {timeinterval(r['integration_seconds'])} | {timeinterval(r['cpu_seconds'])} |" for r in local['rows'])
ratios='\n'.join(f"| {r['fluid'].upper()} | {label(r)} | {interval(r['paired_MOC_over_PRC'])} | {interval(r['paired_MOC_over_PRC_cpu'])} | {r['PRC_faster_blocks']}/30 | {r['paired_MOC_over_PRC']['minimum']:.3f}–{r['paired_MOC_over_PRC']['maximum']:.3f} |" for r in local['rows'] if r['method']=='prc')
effects='\n'.join(f"| {r['fluid'].upper()} | {r['accepted_step_count_ratio']:.4f} | {interval(r['paired_pipewise_over_global_PRC'])} | {interval(r['paired_pipewise_over_global_PRC_cpu'])} | {interval(r['cost_ratio_divided_by_step_ratio'])} |" for r in local['gate_effect'])
sensitivity='\n'.join(f"| {r['fluid'].upper()} | {label(r)} | {interval(r['paired_MOC_over_PRC'])} | {interval(r['paired_MOC_over_PRC_cpu'])} | {r['PRC_faster_blocks']}/30 |" for r in cloud['rows'] if r['method']=='prc')
contexts=[]
for name in ['before','midpoint','after']:
    d=json.loads((D/f'local_output_session/context_{name}.json').read_text())
    contexts.append(f"- {name}: `{d['load'].strip()}`")
content=f'''# 공개 NG·H2 관망: 동일 실행 환경에서 전역·관별 기준의 비용 비교

작성: 2026-12-07. 원본 PRC와 MOC의 **변경 없는 동일 실행파일**로, 기존 전역 질량 기준의 선택과 추가 관별 기준의 선택을 같은 무작위 블록 안에서 다시 측정했다. 각 설정의 노드 압력 출력 이력은 이전 감사와 바이트 단위로 일치했다. 선택된 시간간격 외의 수치 설정은 그대로이며, 이 문서는 새 최적화나 원고 수정이 아니다.

## 비교 정의와 원본 보존

- 공통 압력 허용조건: 기존 독립 기준해의 압력 변화량으로 정규화한 RMS 0.5%, 최대 2%. 이는 **동일 허용범위**이며, 서로 다른 설정의 실제 압력 오차가 완전히 같다는 뜻은 아니다.
- 기존 전역 PM: `max_t |Σ_e R_e(t)| / Σ_e m_e(0) ≤ 0.001`.
- 추가 관별 PM: `max_e max_t |R_e(t)| / m_e(0) ≤ 0.001`.
- 관별 조건의 기존 선택은 NG 18 s, H2 6 s이다. 이전 제한된 5-km 정련 탐색의 선택을 고정하고, 이번 시간 측정으로 다시 고르지 않았다.
- 원래 전역 기준의 수치와 과거 1.82/1.67배 결과를 관별 기준의 결과로 바꾸어 부르지 않는다. 과거 실행파일·기록·제출 원고는 변경하지 않았다.

| 유체 | 설정 | Δt (s) | 실제 단계 수 | 전역 잔차 (%) | 최대 관별 잔차 (%) | 압력 RMS / 최대 (%) |
|---|---|---:|---:|---:|---:|---:|
{rows}

각 유체의 세 설정은 같은 86,400-s 사건, 같은 초기장·경계조건·EOS 및 5-km 격자를 사용한다. 유체 사이의 기존 물성 차이는 유지했다. MOC와 H2 PRC 9.75 s의 마지막 단축 단계도 기존 정책대로 유지한다. 정확한 시간간격과 마지막 단계 길이는 [계획 파일](../experiments/public_gas_timing_control/local_output_session/timing_plan.json)에 보존했다. 관별 잔차는 이전 [질량 감사](public_gas_mass_audit_R1.md)의 값이며, 이번에는 수치 출력이 동일함을 확인하고 외부 관별 관측자는 시간 측정에서 제외했다.

## 시간 측정 방법

동일 `runner_original` SHA-256 `{plan['binary_sha256']}`를 사용했다. Apple clang 21.0.0, `-O3 -DNDEBUG -std=c++17 -DEIGEN_DONT_PARALLELIZE`, {hardware['machdep.cpu.brand_string']}, 메모리 {int(hardware['hw.memsize'])/(1024**3):.0f} GiB. 스레드 관련 환경변수는 모두 1이다. 원래 시간 적분 타이머는 매 단계의 기존 잔차 검사와 메모리 내 노드 기록을 포함하며, 입력 파싱·초기화·출력 시각 정렬·디스크 출력은 제외한다.

설정별 전체 실행 워밍업 1회 이후, 6개 설정을 각 블록 안에서 섞은 30개 완전 블록(총 180회)을 측정했다. 난수 시드와 순서는 두 세션 모두 같고, 각 실행은 별도 프로세스다. 모든 측정값을 유지하며, 블록별 `MOC 적분시간 / PRC 적분시간`을 계산한 뒤 중앙값과 포함형 IQR을 보고한다. **시간 중앙값끼리 나눈 값과 paired ratio의 중앙값은 다를 수 있다.**

처음에는 원시 출력을 CloudDocs에 저장했다. 그 세션에서 1분 시스템 부하가 3.15 → 57.73 → 98.87로 증가했고 FileProvider·메타데이터·썸네일 작업이 관찰되었다. 수치 캠페인이 종료된 후, 같은 설정·바이너리·입력·순서를 유지하여 출력을 macOS 로컬 임시 디렉터리(`/var/folders/.../T/`, CloudDocs 외부)에만 기록하는 통제 반복을 수행했다. 측정이 끝난 뒤에만 원시 결과 압축본과 요약을 R1으로 복사했다. **첫 세션을 버리지 않았으며, 더 빠른 결과를 골라 사용한 것이 아니다.** 이 보고서의 주 표는 저장 위치 통제 반복이다. 일반 운영체제 부하는 제거하지 않았다.

## 로컬 출력 통제 반복 결과

표의 대괄호는 IQR이다. 계산시간은 적분 타이머의 초 단위 값이다.

| 유체 | 설정 | Wall 시간, 중앙값 [IQR] (s) | CPU 시간, 중앙값 [IQR] (s) |
|---|---|---:|---:|
{times}

| 유체 | 설정 | MOC/PRC wall 비 | MOC/PRC CPU 비 | Wall에서 PRC가 빠른 블록 | Wall 비 전체 범위 |
|---|---|---:|---:|---:|---:|
{ratios}

관별 조건의 속도 차이는 전역 조건보다 작다. 여기서 관측된 중앙값을 모든 실행·모든 하드웨어에서의 우월성으로 일반화하지 않는다. 작은 속도 차이는 단일 실행의 wall 값보다 반복 분포와 CPU 동반 지표로 판단한다.

## 기준 변경과 단계 수의 관계

같은 블록에서 관별 선택 PRC의 시간을 전역 선택 PRC의 시간으로 나눴다. 마지막 열은 이를 실제 단계 수 비로 다시 나눈 값이다. 1에 가까우면 두 설정의 단계당 비용이 비슷하고, 비용 증가가 단계 수 증가와 대체로 일치함을 뜻한다. 단계당 비의 차이는 시간간격에 따른 연산·수렴 이력과 실행 변동이 함께 포함된다.

| 유체 | 관별/전역 단계 수 | 관별/전역 wall 시간 비 | 관별/전역 CPU 시간 비 | Wall 시간 비 / 단계 수 비 |
|---|---:|---:|---:|---:|
{effects}

이 비교는 같은 컴파일러·실행파일·사건에서 시간간격 선택에 따른 비용 차이를 직접 분리한다. 과거 서로 다른 컴파일러에서 측정된 숫자의 차이를 오직 하나의 원인으로 설명하는 것은 피한다. 새 동일 환경 비교에서 관측된 단계 수 효과로 한정한다. 새로운 시간간격이나 격자를 검색한 것이 아니므로 전역 최적 비용이라고 표현하지 않는다.

## 보존한 CloudDocs 출력 세션

| 유체 | 설정 | MOC/PRC wall 비 | MOC/PRC CPU 비 | Wall에서 PRC가 빠른 블록 |
|---|---|---:|---:|---:|
{sensitivity}

첫 세션의 wall/CPU 차이 점검 표시는 {cloud['total_wall_cpu_flags']}/180회, 로컬 통제 반복은 {local['total_wall_cpu_flags']}/180회다. 표시는 기존 기준 `CPU≤1.05·wall+0.002` 및 `wall≤1.2·CPU+0.005`를 만족하지 못한 실행 수이며, 삭제 기준으로 사용하지 않았다. 결과는 모든 실행을 포함한다.

로컬 반복의 시스템 부하 기록:

{chr(10).join(contexts)}

## 검증과 재현 자료

- 총 186개 출력 이력(워밍업 6회 포함)이 이전 감사의 `nodes.csv`와 SHA-256까지 동일했다. 단계 수, 종료 시간, 1,441개 출력 시점, 방법과 입력 시간간격도 확인했다.
- 별도 점검 스크립트는 원시 실행별 CSV와 집계 CSV를 대조하고, 분석 스크립트를 불러오지 않고 NumPy 선형 분위수로 통계를 다시 계산했다. {audit['scalar_statistic_checks']}개 통계값의 최대 절대 차이는 {audit['maximum_statistic_absolute_difference']:.3g}였다.
- [실행·분석 코드 및 계획](../experiments/public_gas_timing_control/README.md), [로컬 반복 원시 타이밍](../experiments/public_gas_timing_control/local_output_session/timing_raw.csv), [요약 JSON](../experiments/public_gas_timing_control/local_output_session/summary.json), [독립 점검](../evidence/public_gas_timing_control/results_local.json).
- 로컬 원시 실행 전체는 `results/public_gas_timing_control_local_runs.tar.gz`에 보존했다. 원래 CloudDocs 세션의 전체 실행도 `results/public_gas_timing_control/`에 남아 있다. 모두 로컬 R1 자료이며 이번 작업에서 외부로 업로드하지 않았다.

## 리뷰 대응에 사용할 범위

R2.3/R2.6 대응에서는 전역과 관별 질량 기준을 정의하고, 각 선택의 압력·질량 결과 및 같은 환경에서 얻은 비용을 나란히 제시한다. 추가 관별 조건을 만족시키는 짧은 시간간격은 실행 횟수를 늘려 속도 이득을 줄인다. 이 결과는 PRC의 모든 경우 우월성을 주장하기 위한 것이 아니라, 보존 허용범위에 따라 비용과 정확도가 어떻게 달라지는지 보여주는 제한된 비교다. Case 1 및 PC-PRC의 별도 비용 비교는 이번 공개 이상기체 6조건 반복에 포함하지 않았다.
'''
(R/'docs/public_gas_timing_control_R1.md').write_text(content)
print('Report written:',R/'docs/public_gas_timing_control_R1.md')
