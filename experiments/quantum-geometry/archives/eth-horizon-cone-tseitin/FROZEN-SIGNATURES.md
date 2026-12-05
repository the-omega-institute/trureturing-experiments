# Frozen declarations at a14594fdbd6c637806da1bd7d7106c4f90969612

## D5/S3/Quantum/TensorNetworks/BridgeGraph/QuantumMaxFlowMinCut.lean
[Upstream source](https://github.com/the-omega-institute/trureturing/blob/a14594fdbd6c637806da1bd7d7106c4f90969612/D5/S3/Quantum/TensorNetworks/BridgeGraph/QuantumMaxFlowMinCut.lean)

Frozen statement ID `sha256:06aeda0a0a7b05ee56b3db072016c177d52684f278224603dac7e149e7c4f8ee`.

```lean
namespace D5.S3.Quantum.TensorNetworks.BridgeGraph.QuantumMaxFlowMinCut

def claim : Prop :=
  ∀ a b c d : ℕ, 0 < a → a ≤ b → 0 < c → c ≤ d →
    a * a + b * b ≤ 3 * a * b → c * c + d * d ≤ 3 * c * d →
    QMaxFlow a b c d = QMinCut a b c d ∧
      QMinCut a b c d = min (a * d) (b * c)

theorem result : claim

end D5.S3.Quantum.TensorNetworks.BridgeGraph.QuantumMaxFlowMinCut
```

## D5/S3/Quantum/TensorNetworks/BridgeGraph/QuantumMaxFlowBound.lean
[Upstream source](https://github.com/the-omega-institute/trureturing/blob/a14594fdbd6c637806da1bd7d7106c4f90969612/D5/S3/Quantum/TensorNetworks/BridgeGraph/QuantumMaxFlowBound.lean)

Frozen statement ID `sha256:06b305ef00d70bec3cf0f07510dc024d6d39db5dfc8aec9d8456823c6e2eda29`.

```lean
namespace D5.S3.Quantum.TensorNetworks.BridgeGraph.QuantumMaxFlowBound

def QMinCut (a b c d : ℕ) : ℕ := min (3 * a * c) (min (a * d) (b * c))

theorem cone_QMinCut {a b c d : ℕ} (ha : 0 < a) (hc : 0 < c)
    (hab : a * a + b * b ≤ 3 * a * b)
    (hcd : c * c + d * d ≤ 3 * c * d) :
    QMinCut a b c d = min (a * d) (b * c)

end D5.S3.Quantum.TensorNetworks.BridgeGraph.QuantumMaxFlowBound
```

## D5/S3/Observer/Tomography/FiniteRankConcentrationModeBound.lean
[Upstream source](https://github.com/the-omega-institute/trureturing/blob/a14594fdbd6c637806da1bd7d7106c4f90969612/D5/S3/Observer/Tomography/FiniteRankConcentrationModeBound.lean)

Frozen statement ID `sha256:9eed3d89d4955c0693aef4fea4a4ee687b30ab3a641ef049527d6681d6b46b53`.

```lean
namespace D5.S3.Observer.Tomography.FiniteRankConcentrationModeBound

theorem finite_rank_concentration_mode_bound
    (concentrationEigenvalue : ℕ → ℝ) (intervalRadius frequencyMeasure threshold : ℝ)
    (hNonneg : ∀ j, 0 ≤ concentrationEigenvalue j)
    (hSummable : Summable concentrationEigenvalue)
    (hTrace : ∑' j, concentrationEigenvalue j =
      intervalRadius * frequencyMeasure / Real.pi)
    (hThreshold : 0 < threshold) :
    Set.Finite {j | threshold ≤ concentrationEigenvalue j} ∧
      (({j | threshold ≤ concentrationEigenvalue j} : Set ℕ).ncard : ℝ) ≤
        intervalRadius * frequencyMeasure / (Real.pi * threshold)

end D5.S3.Observer.Tomography.FiniteRankConcentrationModeBound
```

## D5/S3/Quantum/Measurements/FiniteMemoryHistoryCapacity.lean
[Upstream source](https://github.com/the-omega-institute/trureturing/blob/a14594fdbd6c637806da1bd7d7106c4f90969612/D5/S3/Quantum/Measurements/FiniteMemoryHistoryCapacity.lean)

Frozen statement ID `sha256:b941b8f988de974faf219875e0fcd12c6f75044ad1d886e25a6efa2b151d3b3b`.

```lean
namespace D5.S3.Quantum.Measurements.FiniteMemoryHistoryCapacity

theorem finite_memory_history_capacity {N d : Nat}
    (rho E : Fin N → Matrix (Fin d) (Fin d) ℂ)
    (hRho : ∀ i, (rho i).PosSemidef ∧ (rho i).trace = 1)
    (hE : ∀ j, (E j).PosSemidef)
    (hSum : ∑ j, E j = 1)
    (hPairing : ∀ i j, (E j * rho i).trace = if i = j then 1 else 0) :
    N ≤ d

end D5.S3.Quantum.Measurements.FiniteMemoryHistoryCapacity
```

## D5/S3/Quantum/Dynamics/OpenIntegrableCircuitMinDepth.lean
[Upstream source](https://github.com/the-omega-institute/trureturing/blob/a14594fdbd6c637806da1bd7d7106c4f90969612/D5/S3/Quantum/Dynamics/OpenIntegrableCircuitMinDepth.lean)

Frozen statement ID `sha256:506538fadb7e769355523dcb17dd81c61ac7568f3887d3da683617ce1b58d8f1`.

```lean
namespace D5.S3.Quantum.Dynamics.OpenIntegrableCircuitMinDepth

theorem result (N κ : ℕ) (hκ : 1 ≤ κ) (hN : 2 * κ ≤ N) : minDepth N κ = N / (κ + 1) + 1

end D5.S3.Quantum.Dynamics.OpenIntegrableCircuitMinDepth
```

## D5/S3/ConceptDynamics/DefinitionEscape/RelativeSemanticDiagonal.lean
[Upstream source](https://github.com/the-omega-institute/trureturing/blob/a14594fdbd6c637806da1bd7d7106c4f90969612/D5/S3/ConceptDynamics/DefinitionEscape/RelativeSemanticDiagonal.lean)

Frozen statement ID `sha256:957023a4124f6ab871743dc9586757c92c2b0b3ecaa419007d5a217b05742af4`.

```lean
namespace D5.S3.ConceptDynamics.DefinitionEscape.RelativeSemanticDiagonal

theorem relative_semantic_diagonal_ne_listed_decode
    {Address Coordinate Output : Type*}
    (twist : Output → Output)
    (latent : Concept Address Coordinate)
    (decoderCatalog : Address → Coordinate → Output)
    (fixedPointFree : ∀ output, twist output ≠ output)
    (address : Address) :
    relativeSemanticDiagonal twist latent decoderCatalog ≠
      decoderCatalog address ∘ latent

theorem relative_semantic_diagonal_target_inadequate_of_surjective
    {Address Coordinate Output : Type*}
    (twist : Output → Output)
    (latent : Concept Address Coordinate)
    (decoderCatalog : Address → Coordinate → Output)
    (fixedPointFree : ∀ output, twist output ≠ output)
    (complete : Function.Surjective decoderCatalog) :
    ¬TargetAdequate latent
      (relativeSemanticDiagonal twist latent decoderCatalog)

end D5.S3.ConceptDynamics.DefinitionEscape.RelativeSemanticDiagonal
```

