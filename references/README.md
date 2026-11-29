# WQCC Planner 연구 참고문헌

연구 확장판에서 검토한 arXiv 판본 11건(신규 논문 10편과 ShotQC v4)과 학술지 논문 7편의 원문, 서지정보, 논문별 영문 TeX·PDF 요약은 [추가 참고문헌 목록](extension/README.md)에 있습니다.

2026년 11월 29일 기준, 공식 WQCC 과제 안내 및 워크북 3종에서 직접 인용한 논문 8편과 이 실험에 관련해 추가 선별한 선행연구 12편을 수록했다. 연도는 arXiv 최초 등록 연도다. 공식 자료가 버전을 지정한 6편은 해당 판본을 보관했다. 각 링크는 보관한 판본과 연결된다. [공식 과제 자료](https://github.com/quantumgrad/Qiskit-Fall-Fest-2026/blob/e6d8a048e62ee5280077e6a6ab6e9c94c038e691/QFF26-hackathon-prompts/WQCC%20Planner%20Materials.zip)

[20편 영문 요약 · TeX와 PDF 일괄 다운로드](wqcc-paper-notes.zip) · [BibTeX](references.bib) · [원문 파일 정보와 SHA-256](manifest.json)

## 먼저 읽을 세 편

1. **Pal 등**은 노이즈가 불균일할 때 절단에 적용할 장치 제약을 고른다. 이번 실험은 주어진 후보 계획에서 각 연결의 오류율이 선택을 바꾸는지 시험하므로, 두 연구의 선택 대상과 평가 지표를 구분해 비교할 수 있다. [논문](https://arxiv.org/abs/2604.24422)
2. **Chen 등(ShotQC)**은 복원 분산에 대한 기여도를 보고 측정을 배분한다. 첫 번째 목표에 11,700샷, 두 번째에 300샷이 배정된 WQCC 사례의 후속 비교군으로 적합하다. 적응형 비교에서는 초기 탐색에 사용한 샷도 총예산에 포함해야 한다. [논문](https://arxiv.org/abs/2412.17704v3)
3. **Meulen 등**은 잡음 조건에서 QAOA 와이어 절단 결과가 악화되는 경우를 분석한다. 절단이 실패하는 조건을 기술할 때 참고할 수 있다. 이 논문의 와이어 절단과 이번 실험의 게이트 절단은 서로 다른 구현이다. [논문](https://arxiv.org/abs/2602.03482)

## 공식 인용 논문 8편

### 1. Simulating Large Quantum Circuits on a Small Quantum Computer

Tianyi Peng; Aram Harrow; Maris Ozols; Xiaodi Wu (2019). 작은 장치에서 큰 회로를 모사할 때 회로의 분할 구조가 계산 비용에 미치는 영향을 분석한다.

[arXiv 1904.00102v2](https://arxiv.org/abs/1904.00102v2) · [PDF 다운로드](https://arxiv.org/pdf/1904.00102v2) · [출판본 DOI](https://doi.org/10.1103/PhysRevLett.125.150504) · [영문 요약 PDF](paper-notes/1904.00102_clustered-simulation.pdf) · [TeX](paper-notes/1904.00102_clustered-simulation.tex)

### 2. Constructing a virtual two-qubit gate by sampling single-qubit operations

Kosuke Mitarai; Keisuke Fujii (2019). 두 큐비트 게이트를 부호가 있는 국소 연산들의 합으로 대체한다. 1번 노트북에서 절단 조각의 측정 평균을 결합하는 근거다.

[arXiv 1909.07534v2](https://arxiv.org/abs/1909.07534v2) · [PDF 다운로드](https://arxiv.org/pdf/1909.07534v2) · [출판본 DOI](https://doi.org/10.1088/1367-2630/abd7bc) · [영문 요약 PDF](paper-notes/1909.07534_virtual-two-qubit-gate.pdf) · [TeX](paper-notes/1909.07534_virtual-two-qubit-gate.tex)

### 3. Cutting circuits with multiple two-qubit unitaries

Lukas Schmitt; Christophe Piveteau; David Sutter (2023). 두 큐비트 게이트 여러 개를 함께 분해할 때 가능한 최소 샘플링 비용을 분석한다. 절단 수와 복원 비용이 어떤 관계인지 살필 때 유용하다.

[arXiv 2312.11638v4](https://arxiv.org/abs/2312.11638v4) · [PDF 다운로드](https://arxiv.org/pdf/2312.11638v4) · [출판본 DOI](https://doi.org/10.22331/q-2025-02-18-1634) · [영문 요약 PDF](paper-notes/2312.11638_joint-gate-cutting.pdf) · [TeX](paper-notes/2312.11638_joint-gate-cutting.tex)

### 4. Optimal wire cutting with classical communication

Lukas Brenner; Christophe Piveteau; David Sutter (2023). 고전 통신 허용 여부에 따라 와이어 절단의 최적 오버헤드가 달라짐을 보인다. WQCC의 게이트 절단과 비교할 이론적 기준이다.

[arXiv 2302.03366v1](https://arxiv.org/abs/2302.03366v1) · [PDF 다운로드](https://arxiv.org/pdf/2302.03366v1) · [출판본 DOI](https://doi.org/10.1109/TIT.2025.3601047) · [영문 요약 PDF](paper-notes/2302.03366_optimal-wire-cutting.pdf) · [TeX](paper-notes/2302.03366_optimal-wire-cutting.tex)

### 5. Doubly optimal parallel wire cutting without ancilla qubits

Hiroyuki Harada; Kaito Wada; Naoki Yamamoto (2023). 보조 큐비트 없는 병렬 와이어 절단에서 측정 오버헤드와 분해 채널 수를 함께 다룬다. 측정 설정 개수와 샷 수를 구별할 때 참고할 수 있다.

[arXiv 2303.07340v2](https://arxiv.org/abs/2303.07340v2) · [PDF 다운로드](https://arxiv.org/pdf/2303.07340v2) · [출판본 DOI](https://doi.org/10.1103/PRXQuantum.5.040308) · [영문 요약 PDF](paper-notes/2303.07340_ancilla-free-wire-cutting.pdf) · [TeX](paper-notes/2303.07340_ancilla-free-wire-cutting.tex)

### 6. Enhanced Quantum Circuit Cutting Framework for Sampling Overhead Reduction

Po-Hung Chen; Dah-Wei Chiou; Bo-Hung Chen; Jie-Hong Roland Jiang (2024). ShotQC는 최종 추정량의 분산에 기여하는 정도에 따라 조각별 샷을 적응적으로 배분하고 절단 매개변수를 최적화한다. 후속 실험에서 비교할 배분 방법이다.

[arXiv 2412.17704v3](https://arxiv.org/abs/2412.17704v3) · [PDF 다운로드](https://arxiv.org/pdf/2412.17704v3) · [영문 요약 PDF](paper-notes/2412.17704_shotqc.pdf) · [TeX](paper-notes/2412.17704_shotqc.tex)

### 7. A Quantum Approximate Optimization Algorithm

Edward Farhi; Jeffrey Goldstone; Sam Gutmann (2014). QAOA 원 논문이다. WQCC의 그래프 회로에서 각도를 고정한 뒤 측정하는 비용함수의 배경을 제공한다.

[arXiv 1411.4028v1](https://arxiv.org/abs/1411.4028v1) · [PDF 다운로드](https://arxiv.org/pdf/1411.4028v1) · [영문 요약 PDF](paper-notes/1411.4028_qaoa.pdf) · [TeX](paper-notes/1411.4028_qaoa.tex)

### 8. A variational eigenvalue solver on a quantum processor

Alberto Peruzzo; Jarrod McClean; Peter Shadbolt; Man-Hong Yung; Xiao-Qi Zhou; Peter J. Love; Alán Aspuru-Guzik; Jeremy L. O'Brien (2013). VQE의 양자 측정과 고전 최적화 절차를 제시한다. WQCC가 다루는 고정된 상태의 에너지 추정 단계에 해당하는 배경이다.

[arXiv 1304.3061v1](https://arxiv.org/abs/1304.3061v1) · [PDF 다운로드](https://arxiv.org/pdf/1304.3061v1) · [출판본 DOI](https://doi.org/10.1038/ncomms5213) · [영문 요약 PDF](paper-notes/1304.3061_variational-eigensolver.pdf) · [TeX](paper-notes/1304.3061_variational-eigensolver.tex)


## 추가 선행연구 12편

### 9. Noise-aware selection of circuit cutting strategies under hardware noise non-uniformity

Debarthi Pal; Ritajit Majumdar; Padmanabha Venkatagiri Seshadri; Anupama Ray; Yogesh Simmhan (2026). 저오류 큐비트·커플러가 모인 영역에 맞춰 절단에 적용할 장치 제약을 선택한다. 물리적 위치별 잡음을 고려한다는 점에서 가장 가까운 선행연구다.

[arXiv 2604.24422v1](https://arxiv.org/abs/2604.24422v1) · [PDF 다운로드](https://arxiv.org/pdf/2604.24422v1) · [영문 요약 PDF](paper-notes/2604.24422_hardware-aware-cut-selection.pdf) · [TeX](paper-notes/2604.24422_hardware-aware-cut-selection.tex)

### 10. MAESTROCUT: Dynamic, Noise-Adaptive, and Secure Quantum Circuit Cutting on Near-Term Hardware

Samuel Punch; Krishnendu Guha (2025). MaestroCut은 드리프트와 분산 추정에 맞춰 회로를 다시 분할하고 샷을 재배분하는 방법을 제안한다. 고정 예산에서 정적 규칙과 적응형 규칙을 비교할 근거다.

[arXiv 2509.00811v1](https://arxiv.org/abs/2509.00811v1) · [PDF 다운로드](https://arxiv.org/pdf/2509.00811v1) · [영문 요약 PDF](paper-notes/2509.00811_maestrocut.pdf) · [TeX](paper-notes/2509.00811_maestrocut.tex)

### 11. Noise-Adaptive Compiler Mappings for Noisy Intermediate-Scale Quantum Computers

Prakash Murali; Jonathan M. Baker; Ali Javadi Abhari; Frederic T. Chong; Margaret Martonosi (2019). 장치 보정값을 이용해 큐비트 배치와 라우팅을 선택하고 IBM 장비에서 평가한다. 물리 연결별 오류를 사용하는 직접 실행 대조군을 설계할 때 참고할 수 있다.

[arXiv 1901.11054v1](https://arxiv.org/abs/1901.11054v1) · [PDF 다운로드](https://arxiv.org/pdf/1901.11054v1) · [영문 요약 PDF](paper-notes/1901.11054_noise-adaptive-mapping.pdf) · [TeX](paper-notes/1901.11054_noise-adaptive-mapping.tex)

### 12. CutQC: Using Small Quantum Computers for Large Quantum Circuit Evaluations

Wei Tang; Teague Tomesh; Martin Suchara; Jeffrey Larson; Margaret Martonosi (2020). CutQC는 절단점을 선택하고 부분회로 출력에서 전체 결과를 복원한다. 자동 분할과 고전적 복원 비용을 다룬 시스템 선행연구다.

[arXiv 2012.02333v3](https://arxiv.org/abs/2012.02333v3) · [PDF 다운로드](https://arxiv.org/pdf/2012.02333v3) · [출판본 DOI](https://doi.org/10.1145/3445814.3446758) · [영문 요약 PDF](paper-notes/2012.02333_cutqc.pdf) · [TeX](paper-notes/2012.02333_cutqc.tex)

### 13. Quantum Circuit Cutting with Maximum Likelihood Tomography

Michael A. Perlin; Zain H. Saleem; Martin Suchara; James C. Osborn (2020). 조각 측정 데이터에서 최대우도 단층촬영으로 물리적으로 가능한 출력 분포를 복원한다. 유한 샷에서 추정기의 선택이 결과에 미치는 영향을 다룬다.

[arXiv 2005.12702v4](https://arxiv.org/abs/2005.12702v4) · [PDF 다운로드](https://arxiv.org/pdf/2005.12702v4) · [출판본 DOI](https://doi.org/10.1038/s41534-021-00390-6) · [영문 요약 PDF](paper-notes/2005.12702_fragment-tomography.pdf) · [TeX](paper-notes/2005.12702_fragment-tomography.tex)

### 14. Fast quantum circuit cutting with randomized measurements

Angus Lowe; Matija Medvidović; Anthony Hayes; Lee J. O'Riordan; Thomas R. Bromley; Juan Miguel Arrazola; Nathan Killoran (2022). 무작위 측정·상태 준비 채널을 사용해 회로를 절단한다. 와이어 절단에서 측정 방법에 따른 표본 복잡도를 비교할 수 있다.

[arXiv 2207.14734v2](https://arxiv.org/abs/2207.14734v2) · [PDF 다운로드](https://arxiv.org/pdf/2207.14734v2) · [출판본 DOI](https://doi.org/10.22331/q-2023-03-02-934) · [영문 요약 PDF](paper-notes/2207.14734_randomized-wire-cutting.pdf) · [TeX](paper-notes/2207.14734_randomized-wire-cutting.tex)

### 15. Circuit knitting with classical communication

Christophe Piveteau; David Sutter (2022). 부분회로 사이에 고전 통신을 허용하는 조건에서 비국소 게이트의 준확률 분해 비용을 분석한다.

[arXiv 2205.00016v3](https://arxiv.org/abs/2205.00016v3) · [PDF 다운로드](https://arxiv.org/pdf/2205.00016v3) · [출판본 DOI](https://doi.org/10.1109/TIT.2023.3310797) · [영문 요약 PDF](paper-notes/2205.00016_circuit-knitting.pdf) · [TeX](paper-notes/2205.00016_circuit-knitting.tex)

### 16. Evaluating Quantum Wire Cutting for QAOA: Performance Benchmarks in Ideal and Noisy Environments

Michel Meulen; Niels M. P. Neumann; Jasper Verbree (2026). QAOA 와이어 절단을 이상·잡음 시뮬레이션에서 비교한다. 절단 후 조각이 많아지는 조건에서 정확도가 악화되는 사례를 다룬다.

[arXiv 2602.03482v1](https://arxiv.org/abs/2602.03482v1) · [PDF 다운로드](https://arxiv.org/pdf/2602.03482v1) · [영문 요약 PDF](paper-notes/2602.03482_qaoa-wire-cut-benchmarks.pdf) · [TeX](paper-notes/2602.03482_qaoa-wire-cut-benchmarks.tex)

### 17. Circuit cutting with classical side information

Christophe Piveteau; Lukas Schmitt; David Sutter (2025). 부분회로의 중간 측정에서 얻은 고전 정보를 복원에 쓸 때 샘플링 비용이 줄어드는 조건을 분석한다.

[arXiv 2503.22384v1](https://arxiv.org/abs/2503.22384v1) · [PDF 다운로드](https://arxiv.org/pdf/2503.22384v1) · [출판본 DOI](https://doi.org/10.1103/38mx-36k6) · [영문 요약 PDF](paper-notes/2503.22384_classical-side-information.pdf) · [TeX](paper-notes/2503.22384_classical-side-information.tex)

### 18. Optimized Circuit Cutting for QAOA Sampling Tasks

Friedrich Wagner; Christian Ufrecht; Martin Braun; Daniel D. Scherer (2025). 학습된 QAOA 회로에서 해 비트열을 샘플링하는 과제에 절단을 적용한다. 하드웨어 잡음 감소와 샘플 분포 변화 사이의 절충을 다룬다.

[arXiv 2507.06649v1](https://arxiv.org/abs/2507.06649v1) · [PDF 다운로드](https://arxiv.org/pdf/2507.06649v1) · [영문 요약 PDF](paper-notes/2507.06649_qaoa-sampling.pdf) · [TeX](paper-notes/2507.06649_qaoa-sampling.tex)

### 19. Deterministic improvements of quantum measurements with grouping of compatible operators, non-local transformations, and covariance estimates

Tzu-Ching Yen; Aadithya Ganeshram; Artur F. Izmaylov (2022). 호환되는 Pauli 항의 그룹화와 공분산 추정으로 필요한 측정량을 줄이는 방법을 비교한다. 같은 샷으로 여러 항을 측정할 때의 배분·분산 분석과 연결된다.

[arXiv 2201.01471v3](https://arxiv.org/abs/2201.01471v3) · [PDF 다운로드](https://arxiv.org/pdf/2201.01471v3) · [영문 요약 PDF](paper-notes/2201.01471_pauli-grouping.pdf) · [TeX](paper-notes/2201.01471_pauli-grouping.tex)

### 20. Predicting Many Properties of a Quantum System from Very Few Measurements

Hsin-Yuan Huang; Richard Kueng; John Preskill (2020). 고전 그림자(classical shadows)를 통해 한 측정 기록 집합에서 여러 관측량을 추정한다. 서로 다른 목표가 측정 샷을 공유하는 방법을 검토할 출발점이다.

[arXiv 2002.08953v2](https://arxiv.org/abs/2002.08953v2) · [PDF 다운로드](https://arxiv.org/pdf/2002.08953v2) · [출판본 DOI](https://doi.org/10.1038/s41567-020-0932-7) · [영문 요약 PDF](paper-notes/2002.08953_classical-shadows.pdf) · [TeX](paper-notes/2002.08953_classical-shadows.tex)
