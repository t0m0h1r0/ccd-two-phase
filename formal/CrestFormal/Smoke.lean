import Mathlib.LinearAlgebra.Matrix.DotProduct
import Mathlib.Basic.Real.Basic

/-! 環境の動作の確かめ（CREST の定理ではない）。Mathlib の行列と実数が使え、入口の確かめが全て通る事だけを見る。 -/

namespace CrestFormal.Smoke

open Matrix

/-- 内積は順を替えても同じ。 -/
theorem dot_comm {n : ℕ} (u v : Fin n → ℝ) : u ⬝ᵥ v = v ⬝ᵥ u :=
  dotProduct_comm u v

end CrestFormal.Smoke
