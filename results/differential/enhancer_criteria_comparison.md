# 인핸서 정의 기준 3자 비교 — Tao 2021 / Luo 2022 PNAS / 우리 파이프라인

| 항목 | Tao et al. 2021 (Dev Cell) | Luo/Tao et al. 2022 (PNAS) | 우리 (05_differential.sh) |
|---|---|---|---|
| 정의의 축(anchor) | **유전자 기준** — HC 유전자의 인핸서 | **유전자좌 기준** — Atoh1 locus 한 곳 | **접근성 기준** — HC에 특이한 열린 영역 |
| 출발 집합 | P1 HC + P1 SC ATAC 피크 합집합 | P1 HC ATAC 피크 (rep 2개, 각 ~500 HC) | 개별 샘플 ATAC 피크 union 76,375 |
| 유전자 연결 | DESeq2 HC 유전자 (baseMean>50, RPKM>1, |FC|>2, padj<0.01) | Atoh1 단일 유전자 | 없음 |
| 거리 규칙 | TSS 기준 상·하류 **2–200 kb** | Atoh1 locus 내 (~ -2 ~ +40 kb) | TSS에서 **>2 kb** (원거리) — 상한 없음 |
| 히스톤 마크 요구 | **필수** — active = H3K4me1+ & H3K27ac+, inactive = H3K4me1 only, unmarked = 둘 다 없음 | 없음 (ATAC 피크만) | 없음 |
| 세포형 특이성 요구 | **없음 (의도적)** — "accessible and primed by H3K4me1 in both P1HC and P1SC" 가 논지의 핵심 | GNP(소뇌) ATAC과 대조해 peak3/4 특이 확인 | **필수** — |log2FC|≥1, 리플리케이트 일치, 그룹 평균 ≥0.5 |
| 정규화 | MACS2 FDR<0.01 피크 존재 여부 | 피크 존재 여부 | **in-peak(reads-in-peaks) 정규화 후 신호 강도 비교** |
| 기능 검증 | ATOH1 CUT&RUN 겹침 (active 중 1,212) | **hsp68-EGFP 형질전환 리포터 + CRISPR 결실** | 없음 |
| 결과 개수 | active 2,894 / inactive 4,239 / unmarked 3,407 | **3개** (Eh1, Eh2, Eh3) + 프로모터 | **6,197** (HC-특이 원거리) |

## 핵심: 세 기준은 서로 다른 대상을 가리킨다

- Tao = "**hair cell 유전자의** 인핸서" (HC에서 켜지는 유전자에 붙은 조절요소)
- PNAS = "**기능이 증명된** Atoh1 인핸서" (수가 적은 게 당연 — 한 유전자좌만 봄)
- 우리 = "**hair cell에 특이하게 열린** 영역"

같은 단어를 쓰지만 논리적으로 다른 집합이다. 우리 데이터로 Tao 규칙을 재현해 교차표를 만들면:

```
Tao 규칙 재현: ATAC union 76,375 중 HC 유전자 2~200 kb 안 = 9,640
  active   (K4me1+ & K27ac+) : 4,764   (논문 2,894)
  inactive (K4me1+ only)     : 2,402   (논문 4,239)
  unmarked                   : 1,479   (논문 3,407)

Tao 의 active enhancer (n=4,764) 를 우리 분류로 나누면
  HC_specific   1,294  (27.2%)
  SC_specific     331  (6.9%)
  shared        1,436  (30.1%)
  low           1,703  (35.7%)
```

⇒ **우리 HC-특이 필터를 통과하는 Tao active enhancer 는 27.2% 뿐.** 나머지 대부분(shared 30%)은
HC/SC 양쪽에서 열려 있는 요소 — 즉 "SC에 primed 되어 있는 인핸서"이고, 이것이 바로
decommissioning 질문의 핵심 대상이다. 우리 정의는 그걸 **구조적으로 배제**하고 있다.

## 우리 정의의 약점 (수치로)

- HC 인핸서 6,197개 중 최근접 유전자가 HC 유전자인 것 7.5% vs SC 유전자 6.4% → **1.17배** (거의 무작위)
- 대조: SC 인핸서는 15.9% vs 3.1% → 5.1배
- 다만 61.6% 가 HC H3K27ac, 72.7% 가 HC H3K4me1 을 보유하고 Eh1/Eh2/Eh3 은 모두 통과
- 티어: A 6,197 (현재) / B 3,817 (+H3K27ac) / C 376 (+최근접 HC 유전자) / D 462

## 이전 랩 멤버의 비판에 대해

타당한 지점은 두 가지다. (1) **±200 kb 창**이 매우 넓어 유전자 하나당 수십 개의 피크가 후보로 들어오고,
mm10에서 이 창은 게놈의 상당 부분을 덮는다. (2) active/inactive를 **마크 존재 여부(이진)** 로만 나누고
신호 강도나 HC 특이성을 요구하지 않았다.
다만 (2)는 Tao의 설계 의도였다 — 논문의 주장 자체가 "이 요소들은 P1 HC와 P1 SC **양쪽에서** 열려 있고
H3K4me1로 primed 되어 있다"이므로, HC 특이성을 요구했다면 논지가 성립하지 않는다.
따라서 "대충 다 HC-specific enhancer라고 불렀다"는 요약은 정확하지 않고,
"HC 유전자 근처 + 마크 있는 것을 다 넣었다(창이 넓다)"가 정확한 비판이다.

## 권고

우리 세트를 Tao식으로 바꾸는 게 아니라, **두 세트를 나란히 유지**한다.
- Set A (기존) : HC-특이 접근성 6,197 — "HC에서만 열리는 곳"
- Set B (신규) : Tao식 유전자 앵커 + 마크 정의 4,764 active — "HC 유전자의 인핸서, SC에도 열려 있을 수 있음"
DynaTag Sox2/β-catenin 신호는 **Set B 위에서** 봐야 primed-in-SC 인핸서를 놓치지 않는다.
