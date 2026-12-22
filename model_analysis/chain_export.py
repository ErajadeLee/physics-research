# Copyright 2026 Shi-Yu Li
# SPDX-License-Identifier: Apache-2.0

"""Export a single cyclic generator from a certified finite breaking-chain endpoint."""
from physics_core import Model, CyclicEmbedding
from .chain_finite import finite_embedding_candidates


def _extract(report, ir_factor, solution_id, max_elements):
    """Recheck the finite homomorphism, its recorded endpoint and the bound model IDs.

    No verification of scalar potential dynamics or low-energy decoupling is implied.
    A solution can have several paths, but exactly one endpoint embedding.
    """
    if not isinstance(report, dict) or report.get("task") != "chains" or report.get("status") != "found":
        raise ValueError("Expected a successful chains report.")
    uv = Model.from_document(report.get("uv_model"))
    ir = Model.from_document(report.get("ir_model"))
    if (uv.model_id, ir.model_id) != (report.get("uv_model_id"), report.get("ir_model_id")):
        raise ValueError("The UV or IR field table does not match its model ID.")
    source, target = uv.to_document(), ir.to_document()
    solutions = report.get("solutions")
    if not isinstance(solutions, list) or any(not isinstance(s, dict) for s in solutions):
        raise ValueError("Expected a list of chain solutions.")
    selected = [s for s in solutions if solution_id is None or s.get("id") == solution_id]
    if len(selected) != 1:
        raise ValueError("Select exactly one solution by solution_id.")
    sol = selected[0]
    if (sol.get("endpoint_certification") != "verified_in_reported_symmetry_scope"
            or not sol.get("chains") or not sol.get("nodes")):
        raise ValueError("The selected solution has no certified path.")
    factors = [g for g in (*source["groups"], *target["groups"]) if g["kind"] in ("cyclic", "finite")]
    if any(g["kind"] != "cyclic" for g in factors):
        raise ValueError("Only explicitly cyclic finite products are supported by this export.")
    recorded = sol.get("finite_embedding", {})
    if not isinstance(recorded, dict) or recorded.get("verified") is not True or not recorded.get("element_images"):
        raise ValueError("The finite embedding has not been verified.")
    checked, = finite_embedding_candidates(
        source["groups"], target["groups"], element_images=recorded["element_images"],
        max_elements=max_elements)["candidates"]
    if any(recorded.get(k) != checked[k] for k in ("parent_factors", "target_factors", "generator_images",
                                                  "target_elements", "parent_order", "target_order")):
        raise ValueError("Inconsistent embedding in the selected chain.")
    end = sol["nodes"][-1]
    if not any(path and path[-1] == end["id"] for path in sol["chains"]):
        raise ValueError("No path reaches the reported endpoint.")
    residual = end["residual_symmetry"]["discrete"]
    data = residual["embedding"]
    if (residual["status"] != "complete" or data["factor_order"] != checked["parent_factors"]
            or sorted(data["elements"]) != sorted(checked["element_images"])):
        raise ValueError("Finite embedding and reported unbroken subgroup disagree.")
    if ir_factor not in checked["target_factors"]:
        raise ValueError("Unknown cyclic IR factor.")
    generator = [int(k == ir_factor) for k in checked["target_factors"]]
    if generator not in checked["target_elements"]:
        raise ValueError("A nontrivial IR generator is required.")
    image = checked["element_images"][checked["target_elements"].index(generator)]
    result = CyclicEmbedding(uv, ir, {"uv_generator": dict(zip(checked["parent_factors"], image)),
                                      "ir_factor": ir_factor})
    catalogue = {f["id"]: f for f in source["fields"]}
    for background in end["vevs"]:
        if result.charge(catalogue[background["field"]]["representations"]):
            raise ValueError("The specified generator does not preserve the endpoint VEVs.")
    return result

def export_cyclic_embedding(report, ir_factor, *, solution_id=None, max_elements=4096):
    """Extract a verified solution's restriction without recomputing any anomalies."""
    try:
        return _extract(report, ir_factor, solution_id, max_elements)
    except (TypeError, IndexError, KeyError, AttributeError) as error:
        raise ValueError("Incomplete or malformed chain endpoint.") from error
