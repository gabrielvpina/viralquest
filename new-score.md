# Proposta de Evolução do VQ Score Heurístico — Comprimento e Completude (Proposta A)

> Documento de especificação para futura implementação em `viralquest/score_heuristic.py`.
> Branch de referência: `dev-ui` (`v3.0.15`).

---

## 1. Motivação e Diagnóstico

Atualmente, `HeuristicScorer` (`viralquest/score_heuristic.py`) combina três canais de evidência (`blastn` 30%, `blastx` 30%, `hmm` 40%) com penalidades para baixa cobertura da query (`< 30%`), evidência única (`×0.7`), falso positivo não-viral (`×0.2`) e alinhamento ao genoma hospedeiro (`eve_penalty ∈ [0.15, 0.70]`).

O modelo atual apresenta duas lacunas de ordenação em dados reais:

1. **Cegueira ao comprimento absoluto do contig:** atingir `query_coverage = 95%` em um fragmento de **350 nt** exige alinhar apenas ~110 aa (um fragmento de domínio), enquanto em um contig de **3.500 nt** exige >900 aa. No `example.json`, por exemplo, o contig curto `k141_16430` (366 nt, exógeno) recebe `vq_score = 61`, empatando com contigs muito mais informativos de 1.5–2.0 kb (`vq_score = 62–66`).
2. **Ausência de completude relativa à referência (`subject coverage`):** um contig de **9.2 kb** que recupera 85% de um genoma viral de **10.8 kb** (ou 95% de uma RdRp completa) não recebe nenhum diferencial frente a um fragmento de **1.0 kb** que recupera apenas 9% do mesmo genoma com identidade e `qcov` semelhantes.

A **Proposta A** resolve ambos os pontos mantendo os componentes `blastx` e `blastn` dedicados exclusivamente à **qualidade do alinhamento** (`identidade × qcov`), adicionando duas camadas ortogonais e auditáveis:

1. **`length_penalty`** — penalidade contínua para fragmentos curtos (`< 1000 nt`).
2. **`completeness_bonus`** — bônus aditivo/multiplicativo de completude baseado na fração alinhada do subject viral em nucleotídeos (`scov_nt`) e aminoácidos (`scov_aa`).

---

## 2. Camada 1 — Penalidade por Comprimento Absoluto (`length_penalty`)

Aplicada multiplicativamente sobre o score ponderado de todas as sequências, **sem alterar `classification`** (um fragmento viral legítimo continua `"viral"`, apenas ordena abaixo de contigs mais longos com evidência equivalente).

### 2.1 Racional biológico
O platô sem penalidade (`×1.00`) inicia em **`1000 nt`** para não prejudicar genomas completos pequenos ou segmentos individuais curtos de vírus segmentados (*Nanoviridae* ~1.0–1.1 kb/segmento, segmentos menores de *Orthomyxoviridae*/*Reoviridae* ~0.8–1.2 kb, *Partitiviridae* ~1.4 kb, *Circoviridae* ~1.7–2.0 kb).

### 2.2 Faixas e calibração sugerida

| Comprimento do contig (`seq.length`) | Fator `length_penalty` | Redução | Interpretação |
|--------------------------------------|------------------------|---------|---------------|
| `≥ 1000 nt` | `×1.00` | `0%` | Genomas pequenos e segmentos virais completos sem penalidade |
| `750 – 1000 nt` | `×0.90 – ×1.00` | `-10% a 0%` | Desconto leve; já comporta ORF substancial (~250–330 aa) |
| `500 – 750 nt` | `×0.78 – ×0.90` | `-22% a -10%` | Fragmento parcial (~170–250 aa); ordena abaixo de contigs ≥1 kb equivalentes |
| `300 – 500 nt` | `×0.62 – ×0.78` | `-38% a -22%` | Fragmento curto (~100–170 aa); `qcov` facilmente inflada por 1 domínio |
| `< 300 nt` | `×0.55` (piso) | `-45%` | Fragmento muito curto (<100 aa); preserva ordenação relativa entre hits fortes e fracos |

### 2.3 Fórmula contínua (curva suave em log-comprimento ou linear)

Constantes sugeridas em `CALIBRATION`:

```python
LEN_PENALTY_LO_NT:  int   = 250    # comprimento no piso da penalidade
LEN_PENALTY_HI_NT:  int   = 1000   # a partir daqui, fator = 1.0 (sem penalidade)
LEN_PENALTY_MIN:    float = 0.55   # piso máximo de desconto (-45%)
```

Fórmula usando escala logarítmica (alivia mais rápido entre 250→600 nt e suaviza entre 600→1000 nt):

```python
import math

def _length_penalty(length_nt: int) -> float:
    if length_nt >= LEN_PENALTY_HI_NT:
        return 1.0
    if length_nt <= LEN_PENALTY_LO_NT:
        return LEN_PENALTY_MIN
    t = (math.log(length_nt) - math.log(LEN_PENALTY_LO_NT)) / (
        math.log(LEN_PENALTY_HI_NT) - math.log(LEN_PENALTY_LO_NT)
    )
    return round(LEN_PENALTY_MIN + t * (1.0 - LEN_PENALTY_MIN), 4)
```

*(Valores produzidos pela curva log: 250 nt → `0.55`, 300 nt → `0.61`, 400 nt → `0.70`, 500 nt → `0.78`, 750 nt → `0.91`, ≥1000 nt → `1.00` — aderente ponto a ponto à tabela acima.)*

---

## 3. Camada 2 — Bônus de Completude Relativa ao Hit Viral (`completeness_bonus`)

Em vez de usar a razão bruta `qlen / slen` (que seria enganada por contigs quiméricos longos com pequeno trecho viral), utiliza-se a **fração efetivamente alinhada do subject viral (`scov`)** — tanto em nucleotídeos (BLASTn) quanto em aminoácidos (BLASTx).

### 3.1 Definição de `scov`

- **BLASTn viral (nucleotídeos):**
  $$\text{scov}_{\text{nt}} = \min\!\left(1.0,\; \frac{\text{qlen} \times (\text{qcovhsp}/100)}{\text{slen}_{\text{nt}}}\right)$$
  *Disponibilidade:* `BlastnResult.slen` já existe em `viralquest/biodata.py` e no JSON exportado.

- **BLASTx viral (aminoácidos):**
  $$\text{scov}_{\text{aa}} = \min\!\left(1.0,\; \frac{|\text{subject\_end} - \text{subject\_start}| + 1}{\text{slen}_{\text{aa}}}\right)$$
  *Disponibilidade:* adicionar `slen` ao `--outfmt` do DIAMOND e `subject_length: int = 0` em `BlastxResult`, com fallback automático para `len(hit.subject_seq)` (presente em relatórios v3.0.12+).

### 3.2 Salvaguardas contra armadilhas biológicas

1. **Amplicons / depósitos parciais no GenBank:**
   - Ignorar `scov_nt` se `slen_nt < COMP_MIN_SLEN_NT` (`800 nt`) ou se o título (`stitle`) indicar registro parcial (`\bpartial\b`, exceto quando `slen_nt ≥ 2000 nt`).
   - Ignorar `scov_aa` se `slen_aa < COMP_MIN_SLEN_AA` (`200 aa`) ou se `subject_title` contiver `\bpartial\b` com `slen_aa < 500 aa`.
2. **Fragmentos curtos:**
   - O bônus pleno só atua quando `seq.length >= LEN_PENALTY_HI_NT` (`1000 nt`), evitando que um fragmento curto anule sua própria `length_penalty`.
   - Alternativamente, escalar o bônus pelo próprio `length_penalty` (ou desativá-lo abaixo de `1000 nt`). **Recomendação:** ativar somente para `seq.length >= 1000 nt` e `fp_penalty == 1.0` e `eve_penalty == 1.0` (não dar bônus de completude a não-virais ou EVEs!).
3. **Vírus grandes de dsDNA / fagos gigantes (`slen_nt > 30–200 kb`):**
   - Como `completeness_bonus` é estritamente **não-negativo (`≥ 0`)**, um contig excelente de 15 kb alinhando a um *Baculovirus* de 130 kb (`scov_nt = 0.11`) **nunca é penalizado** pelo tamanho do genoma de referência — e ainda pode receber bônus via `scov_aa` se cobrir uma proteína viral completa!
4. **Poliproteínas longas (*Flaviviridae*, *Picornaviridae*):**
   - A rampa de `scov` satura em `85%` (não exige `100%`, tolerando UTRs ausentes nas pontas).

### 3.3 Combinação de `scov_nt` e `scov_aa` + fórmula do bônus

Constantes sugeridas em `CALIBRATION`:

```python
COMP_MIN_SEQ_LEN:  int   = 1000   # bônus só se aplica a contigs >= 1000 nt
COMP_MIN_SLEN_NT:  int   = 800    # ignora referências nt curtas (amplicons)
COMP_MIN_SLEN_AA:  int   = 200    # ignora referências aa muito curtas
COMP_SCOV_LO:      float = 0.30   # abaixo de 30% do subject → bônus 0
COMP_SCOV_HI:      float = 0.85   # >= 85% do subject → bônus máximo
COMP_MAX_BONUS:    float = 12.0   # bônus aditivo máximo (+12 pts, cap em 100)
COMP_NT_WEIGHT:    float = 0.60   # peso nt quando ambos nt e aa são válidos
COMP_AA_WEIGHT:    float = 0.40   # peso aa quando ambos nt e aa são válidos
```

Combinação:
- Se apenas `scov_nt` for válido: `scov = scov_nt`
- Se apenas `scov_aa` for válido: `scov = scov_aa`
- Se ambos forem válidos: `scov = max(COMP_NT_WEIGHT * scov_nt + COMP_AA_WEIGHT * scov_aa, scov_nt, 0.8 * scov_aa)`
  *(garante que tanto um genoma quase completo em nt quanto uma proteína completa em um vírus dsDNA gigante sejam bem recompensados!)*
- Bônus final:
  $$\text{completeness\_bonus} = \text{COMP\_MAX\_BONUS} \times \frac{\text{ramp}(\text{scov},\; 0.30,\; 0.85)}{100}$$
  *(zerado se `seq.length < 1000`, `fp_penalty < 1.0`, `eve_penalty < 1.0`, ou `not present`.)*

---

## 4. Fórmula Final Consolidada do VQ Score

```python
raw_score = sum(applied_w[k] * present[k] for k in present)

# 1. Penalidades multiplicativas
penalized = raw_score * single_penalty * fp_penalty * eve_penalty * length_penalty

# 2. Bônus de completude (apenas viral exógeno >= 1000 nt)
final_score = round(min(100.0, max(0.0, penalized + completeness_bonus)))
```

> **Invariante importante:** `length_penalty` e `completeness_bonus` **nunca alteram `classification` nem `novelty`**. Servem estritamente para melhorar a calibração numérica e a ordenação de prioridade dos contigs virais.

---

## 5. Simulação de Casos Representativos

| Caso | Comprimento | Evidência base (`raw`) | `length_penalty` | `scov_nt` / `scov_aa` | `completeness_bonus` | Score antigo → **Novo** |
|------|-------------|------------------------|------------------|-----------------------|----------------------|-------------------------|
| Fragmento curto exógeno (`k141_16430`) | 366 nt | 61 | `×0.67` | n/a (<1000 nt) | `+0.0` | `61` → **`41`** |
| Vírus pequeno completo (ex. *Nanovirus*) | 1.150 nt | 78 | `×1.00` | 92% nt / 95% aa | `+12.0` | `78` → **`90`** |
| Genoma RNA quase completo (*Flavivirus*) | 9.600 nt | 84 | `×1.00` | 89% nt / 91% aa | `+12.0` | `84` → **`96`** |
| Contig parcial longo em vírus dsDNA 130 kb | 12.000 nt | 76 | `×1.00` | 9% nt / 90% aa | `+9.2` | `76` → **`85`** |
| Fragmento de 1.1 kb em vírus RNA 10 kb | 1.100 nt | 76 | `×1.00` | 11% nt / 18% aa | `+0.0` | `76` → **`76`** |
| EVE completo (3.3 kb, `eve_penalty ×0.16`) | 3.317 nt | 70 | `×1.00` | bloqueado (EVE) | `+0.0` | `11` → **`11`** |

---

## 6. Plano de Implementação Técnica

### 6.1 Coleta de `slen` no BLASTx (DIAMOND)
- **`viralquest/diamond.py`**: adicionar `slen` à lista de colunas do `--outfmt 6` e popular `BlastxResult.subject_length`.
- **`viralquest/biodata.py`**:
  - Em `BlastxResult`: adicionar `subject_length: int = 0` (com property auxiliar `effective_subject_length` retornando `self.subject_length or len(self.subject_seq)`).
  - Em `ScoreComponents`: adicionar `length_penalty: float = 1.0`, `completeness_bonus: float = 0.0`, `scov_nt: float | None = None`, `scov_aa: float | None = None`.
- **`viralquest/eves.py`** (`_blastx_from_dict`): preservar `subject_length` e `subject_seq` na reconstrução para `--reload`.

### 6.2 Cálculo no Scorer Heurístico
- **`viralquest/score_heuristic.py`**:
  - Adicionar as constantes `LEN_PENALTY_*` e `COMP_*` na seção `CALIBRATION`.
  - Implementar `_length_penalty(seq.length)` e `_completeness_bonus(seq, viral_bn, bx, fp_penalty, eve_penalty)`.
  - Registrar ambos em `ScoreComponents` e descrever explicitamente na string `analysis` (ex.: `"Short-contig penalty x0.67 applied (366 nt < 1000 nt)."` e `"Completeness bonus +10.4 applied (BLASTn 84% of 9,850 nt ref; BLASTx 91% of 3,120 aa ref)."`).

### 6.3 UI e Relatórios
- **`viralquest/components/section_viewer.js`** (e sincronizado em `components-report/section_viewer.js`):
  - No painel expandido do Heuristic Score (`_heurColumn`), exibir uma linha discreta para `Length penalty` (quando `< 1.0`) e `Completeness bonus` (quando `> 0`, com `%` da referência nt/aa), no mesmo padrão visual já usado para `EVE penalty`.
  - Atualizar `_heurInfoHTML` (popover `?` do score) documentando a curva de tamanho e o bônus de completude.

### 6.4 Retrocompatibilidade e Testes
- **Retrocompatibilidade (`--reload` em JSONs antigos):**
  - Se `subject_length == 0` e `subject_seq == ""` no BLASTx, `scov_aa` fica `None` (usa `scov_nt` se `BlastnResult.slen > 0`, ou bônus `0` se ambos indisponíveis).
  - Todos os novos campos em `ScoreComponents` têm defaults seguros (`1.0` / `0.0` / `None`).
- **`tests/test_score_heuristic.py`**:
  - Testar monotonicidade de `_length_penalty` entre `250 nt` e `1000 nt` e platô `1.0` acima de `1000 nt`.
  - Testar `_completeness_bonus` para: genoma quase completo (`nt`), proteína completa em dsDNA gigante (`aa`), proteção contra `"partial"` / `slen` curto, bloqueio para contigs `< 1000 nt` e bloqueio para EVEs/não-virais.
  - Testar que `classification` e `novelty` permanecem inalterados.
