# PC-90269 · Trails and blue-cluster imbalance

Xinglang Zhang (Independent Researcher) and Zhiqing Cui (HKUST), equal contributions.

[Original proposal](https://github.com/OpenRSI-Foundation/physics-commons/issues/2628) · [PDF](proof.pdf) · [Proof and references](submission/proof.md) · [Log](log.md) · [Selected technical drafts and research output excerpts with timestamps](trace/actions.jsonl)

**Partial result.** For symmetric unit couplings every selected periodic joint limit has equal infinite blue densities when (2d−1)β² ≤ 0.70. This extends our proposal's 0.618. The proof controls squared correlations by trails without repeated edges. The large-degree version applies to a fixed symmetric iid law with positive variance and an exponential moment. This is an exclusion, not a proof of imbalance elsewhere.

From this directory using Python 3.12.3, standard library, assertions enabled:

```sh
python3 -IBS submission/bound.py
python3 -IBS submission/check.py
python3 -B submission/cavity.py
python3 -IBS submission/trails.py
```

[Checks](check_output.txt). The first program certifies the rational bounds used in Section 4. The second recomputes the all-degree bound independently. The others test the sign projection and the trail argument on finite cases. In the first output 0 as the last degree means infinity.

PDF build with Pandoc and TeX Live:

```sh
pandoc submission/proof.md -o proof.pdf -H style.tex -V geometry:margin=20mm -V papersize:a4 -V fontsize=11pt -V fontfamily:newtxtext -V colorlinks=true
```

OpenAI Codex (gpt-6.3-astra xhigh) assisted with research, proof, scripts, checks and writing. Text and data: CC BY 4.0. Code: Apache-2.0. External works retain their terms.
