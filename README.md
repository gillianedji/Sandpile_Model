# 🌋 Abelian Sandpile Model | Self-Organized Criticality in SAS

### Can a single grain of sand trigger an avalanche?

How can simple local interactions generate complex, scale-free behavior?

This project explores the **Bak–Tang–Wiesenfeld (BTW) Sandpile Model**, a foundational example of **Self-Organized Criticality (SOC)**. Using **SAS/IML**, we investigate how a system can spontaneously evolve toward a critical state without external parameter tuning.

---

## 🎯 Objectives

1. **Simulate** sandpile dynamics on finite two-dimensional grids.
2. **Analyze** avalanche-size distributions and estimate their power-law exponent.
3. **Investigate** avalanche durations and their connection to 1/f noise.
4. **Explore** the Abelian property, spatial symmetries, and fractal-like structures.

## ⚙️ How It Works

The model follows a few simple rules:

- Grains are added to a square grid.
- A site becomes unstable when it contains **4 or more grains**.
- Unstable sites redistribute one grain to each of their four neighbors.
- The process continues until the system stabilizes.
- Grains leaving the grid are lost.

**The result?** A single grain can trigger an avalanche of unpredictable size.

## 🔬 Simulations

Two complementary experiments were conducted:

| Experiment | Configuration | Purpose |
|---|---|---|
| **Centered deposition** | 201 × 201 grid, 1M and 10M grains | Explore spatial patterns, symmetry, and fractal-like structures |
| **Random deposition** | 50 × 50 grid, 100K grains | Analyze avalanche sizes and durations |

For the random-deposition experiment, the first **20,000 grain additions** are excluded as a transient period.

## 📊 Key Results

| Indicator | Estimate |
|---|---|
| Avalanche-size exponent (τ) | **0.97** |
| Weighted duration exponent (α) | **0.50** |
| Predicted spectral exponent (β) | **1.50** |
| Spatial symmetry coefficients | **1.00** |

Using the robust **Theil–Sen estimator**, we find that avalanche-size frequencies are compatible with a power-law distribution:

**P(s) ∝ s⁻⁰·⁹⁷**

The duration-based analysis yields a predicted spectral exponent of **β ≈ 1.50**, suggesting power-law spectral behavior between pink and Brownian noise.

*Note: The spectral exponent is estimated indirectly; the power spectrum is not measured directly.*

## 🛠️ Tools & Methods

- **SAS/IML:** Sandpile simulations and matrix operations
- **PROC FREQ / PROC MEANS:** Avalanche distributions
- **PROC SGPLOT:** Histograms and log-log visualizations
- **Theil–Sen regression:** Robust estimation of power-law exponents

## 🚀 How to Run

1. Open the SAS programs in an environment supporting **SAS/IML**.
2. Run the centered-deposition simulation to generate spatial patterns.
3. Run the random-deposition simulation to collect avalanche statistics.
4. Execute the statistical analysis and visualization procedures.

## 📚 Academic Project

**Le modèle du tas de sable abélien**

*Master 1 Économétrie, Statistiques | November 2026*

**Authors:**
- Gilliane DJIDJOU
- Céline Xin Ci WU
- Djasmine DIAR

The accompanying French-language report provides the theoretical background, mathematical explanations, simulation algorithms, and detailed statistical results.

## 📖 Main Reference

Bak, P., Tang, C., & Wiesenfeld, K. (1987). *Self-organized criticality: An explanation of 1/f noise.* Physical Review Letters, 59(4), 381–384.

---

**💡 Key takeaway:** Simple local rules can produce complex collective dynamics, from small grain redistributions to scale-free avalanches.
