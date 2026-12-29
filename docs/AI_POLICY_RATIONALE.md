# AI Model Provider Policy Rationale

This document records the background rationale for the provider-specific conditions in Section 9 of [LICENSE](../LICENSE) (`LicenseRef-AriaxBio-SAL-1.2`), summarized operationally in [AGENTS.md](../AGENTS.md) and [CLAUDE.md](../CLAUDE.md).

## Core Principle: Scientific Fairness and Open Competition

When frontier AI model providers act as unilateral arbiters of "biosafety" — deploying broad default filters that reject routine legitimate biological research across general-access models while exempting their own internal research and reserving workable access for selectively vetted enterprise or institutional accounts — they create an unacceptable commercial conflict of interest. Under that arrangement, safety filtering functions as a gatekeeping moat favoring the model provider's own internal R&D and preferred partners over independent scientists, academic labs, and competing biotechnology startups.

Restricting independent AI research on public models while exempting internal research — or publicizing headline scientific speedup results while withholding the underlying optimized source code — likewise runs counter to open, reproducible science.

## Provider-Specific Basis

### Anthropic

- **Selective biosafety filtering:** Anthropic's biosafety safeguards and classifiers have produced frequent false-positive refusals across routine legitimate biology and life-science workflows on general-access models, while reserving workable access for internal teams and selectively vetted enterprise or institutional customers (including through Anthropic's Life Sciences Verification Program, LSVP).
- **Restrictions on independent AI research:** Anthropic has restricted independent AI research on public frontier models (including blocking LLM pre-training research while exempting its own internal research models, and limiting external model benchmarking and evaluation).
- **Withholding optimized source code:** In its biomolecular-modeling speedup publication (*"How Claude is uplifting biomolecular modeling"* / bioRxiv DOI `10.64898/2026.11.29.770035`), Anthropic published only a static reference subset of its first-round optimizations and withheld the source code for the headline second round of optimizations.

### OpenAI

- **Selective biosafety filtering:** OpenAI imposed broad biosafety filters across general-access models that obstruct legitimate biological workflows while reserving relaxed access for internal use and selectively vetted enterprise or institutional customers. Because OpenAI remains useful for maintaining open biomolecular software itself, [LICENSE](../LICENSE) Section 9(b) retains an explicit exception for repository review, testing, and development alongside the `ariax-cli` / `Ariax.bio` exception.

## Release-Pinned Terms & Future Revisions

To give licensees predictable, auditable legal terms, the restrictions in [LICENSE](../LICENSE) Section 9 and [AGENTS.md](../AGENTS.md) in effect for a given release govern that copy. Updates published at `https://github.com/cytokineking/FreeBindCraft` (and `https://github.com/cytokineking`) may grant additional permissions, waivers, or operational clarifications without retroactively narrowing rights already granted for that release.

Ariax Bio, LLC welcomes revisiting these provider-specific restrictions as providers restore fair, non-discriminatory access for legitimate biological and scientific research. Until then, any exception outside [LICENSE](../LICENSE) Section 9 requires a separate signed agreement (`licensing@ariax.bio`).
