"""
Build-order planner for PriMut.

The :class:`BuildOrderPlanner` turns a set of target variants (each a list of
mutations) into a minimal, reusable mutagenesis protocol. It greedily reuses
existing constructs (from the primer-generator output and from the variant
databank) as templates so that shared mutations are introduced only once, then
batches remaining primer groups up to ``max_mutations_per_step`` per reaction.
The result is a serialisable :class:`~primut.protocol_model.Protocol`.
"""

from __future__ import annotations

from collections import Counter

from primut.core.mutation import mutation_position
from primut.protocol_model import (
    ExistingVariant,
    Protocol,
    ProtocolMode,
    ProtocolRound,
    ProtocolStep,
    Variant,
)


def _normalize_mut(m: str | tuple[str, int, str]) -> str:
    """Normalise a mutation (string or tuple) to an uppercase ``"S19V"`` string."""
    if isinstance(m, tuple) and len(m) == 3:
        return f"{m[0]}{m[1]}{m[2]}".upper()
    return str(m).strip().upper()


class BuildOrderPlanner:
    """Plan a minimal, reusable SDM protocol from target variants."""

    def __init__(
        self,
        variant_input: list[list[str]],
        max_mutations_per_step: int = 1,
        variant_prefix: str = "",
        primer_sets: list[dict[str, object]] | None = None,
        existing_databank: dict[str, str] | None = None,
        skip_databank: bool = False,
        mode: str = ProtocolMode.STANDARD.value,
    ) -> None:
        """
        Create a planner.

        :param variant_input: list of target variants; each is a list of mutation
            strings (e.g. ``[["N123G", "L58A"], ["N123G"]]``).
        :param max_mutations_per_step: how many primer groups to batch per reaction.
        :param variant_prefix: prefix for generated construct labels (e.g. ``"3FCR-4M-"``).
        :param primer_sets: the primer-generator output (list of dicts with
            ``"mutations"``); used to build the primer groups.
        :param existing_databank: mapping of existing label → comma-joined mutations.
        :param skip_databank: if ``True``, ignore the databank and build from WT.
        :param mode: the protocol mode (``standard`` or ``colony_based``).
        """
        self.variant_input = variant_input
        self.max_mutations_per_step = max_mutations_per_step
        self.variant_prefix = variant_prefix
        self.primer_sets = primer_sets or []
        self.existing_databank = {} if skip_databank else dict(existing_databank or {})
        self.skip_databank = skip_databank
        self.mode = mode

    @staticmethod
    def _get_base_variant(target: tuple[str, ...], existing: dict[tuple[str, ...], str]) -> tuple[str, ...]:
        """Return the largest existing variant whose mutations are a subset of ``target``."""
        best: tuple[str, ...] = ()
        for var in existing:
            if set(var).issubset(target) and len(var) > len(best):
                best = var
        return best

    def plan(self) -> Protocol:
        """
        Plan the mutagenesis protocol.

        :return: a :class:`Protocol` describing the minimal build.
        """
        # 1. Build primer groups from the primer-generator output.
        mutation_to_groups: dict[str, list[int]] = {}
        primer_groups: dict[int, list[str]] = {}
        for idx, primer_set in enumerate(self.primer_sets):
            raw_muts = primer_set.get("mutations", [])
            group_muts = [_normalize_mut(str(m)) for m in (raw_muts if isinstance(raw_muts, list) else [raw_muts])]
            primer_groups[idx] = sorted(group_muts, key=mutation_position)
            for mut in group_muts:
                mutation_to_groups.setdefault(mut, []).append(idx)

        # 2. Load existing variants from the databank.
        existing_variants: dict[tuple[str, ...], str] = {}
        if not self.skip_databank:
            for label, mutation_str in self.existing_databank.items():
                muts = tuple(mutation_str.split(",")) if mutation_str != "(none)" else ()
                existing_variants[muts] = label

        # 3. Sort target variants by mutation frequency (most common first).
        all_mutations = [mut for v in self.variant_input for mut in v]
        mutation_freq = Counter(all_mutations)
        variants = [sorted(v, key=lambda x: (-mutation_freq.get(x, 0), x)) for v in self.variant_input]

        final_variants: dict[str, list[tuple[str, ...]]] = {}
        variant_to_label_map: dict[str, tuple[str, ...]] = {}
        variant_to_final_variant: dict[str, str] = {}
        protocol_by_round: dict[int, list[tuple[str, str, str]]] = {}
        used_variants: dict[tuple[str, ...], str] = {}
        existing_input_variants: dict[str, tuple[str, str]] = {}

        # 4. Determine the next label number from existing labels with our prefix.
        existing_ids = [
            int(v_id[len(self.variant_prefix) :])
            for v_id in self.existing_databank
            if v_id.startswith(self.variant_prefix) and v_id[len(self.variant_prefix) :].isdigit()
        ]
        next_id_num = max(existing_ids, default=0) + 1

        planning_variants: dict[tuple[str, ...], str] = dict(existing_variants)
        if not planning_variants:
            planning_variants[()] = "wildtype"

        # 5. Plan each target variant.
        for target_mutations in variants:
            target = tuple(_normalize_mut(m) for m in target_mutations)
            variant_key_str = ",".join(sorted(target, key=mutation_position))
            variant_label = f"{self.variant_prefix}{next_id_num:02d}"
            target_sorted = tuple(sorted(target, key=mutation_position))

            # 5a. Already present in the databank?
            if not self.skip_databank and variant_key_str in self.existing_databank.values():
                for muts, name in planning_variants.items():
                    if ",".join(sorted(muts, key=mutation_position)) == variant_key_str:
                        target_mut_str = ", ".join(sorted(target, key=mutation_position))
                        existing_input_variants[variant_label] = (name, target_mut_str)
                        variant_to_label_map[variant_label] = target
                        variant_to_final_variant[variant_label] = name
                        used_variants[target_sorted] = name
                        break
                continue

            # 5b. Find the best base variant.
            base_variant = self._get_base_variant(target, planning_variants)
            current_mutations = list(base_variant)
            base_name = planning_variants[base_variant]

            # 5c. Determine needed primer group IDs.
            target_group_ids: list[int] = []
            for mut in target:
                possible = mutation_to_groups.get(mut, [])
                filtered = [
                    gid
                    for gid in possible
                    if all(m in target for m in primer_groups[gid])
                    and any(m not in current_mutations for m in primer_groups[gid])
                ]
                if filtered:
                    best_gid = max(
                        filtered,
                        key=lambda gid: (
                            len([m for m in primer_groups[gid] if m in target]),
                            len(primer_groups[gid]),
                        ),
                    )
                    if best_gid not in target_group_ids:
                        target_group_ids.append(best_gid)

            needed = [gid for gid in target_group_ids if not all(m in current_mutations for m in primer_groups[gid])]

            # 5d. Batch needed groups up to max_mutations_per_step.
            while needed:
                batch_ids = needed[: self.max_mutations_per_step]
                batch_muts: list[str] = []
                for gid in batch_ids:
                    batch_muts.extend(primer_groups[gid])

                test_muts = sorted(set(current_mutations) | set(batch_muts), key=mutation_position)
                test_sorted = tuple(test_muts)

                if test_sorted not in planning_variants:
                    new_name = f"{self.variant_prefix}{next_id_num:02d}"
                    planning_variants[test_sorted] = new_name
                    used_variants[test_sorted] = new_name
                    protocol_by_round.setdefault(len(test_sorted), []).append(
                        (new_name, base_name, ", ".join(batch_muts))
                    )
                    base_name = new_name
                    current_mutations = list(test_muts)
                    self.existing_databank[new_name] = ",".join(test_sorted)
                    next_id_num += 1

                for gid in batch_ids:
                    needed.remove(gid)

            # 5e. Record the final construct for this target.
            final_variants.setdefault(base_name, []).append(target)
            variant_to_label_map[variant_label] = target
            variant_to_final_variant[variant_label] = base_name
            used_variants[target_sorted] = base_name

        # 6. Assemble the Protocol.
        existing_list = [
            ExistingVariant(
                target_mutations=f"{label}: {mut_str}",
                existing_label=existing_label,
            )
            for label, (existing_label, mut_str) in existing_input_variants.items()
        ]

        # Final variants: one per input target, mapping to its final construct.
        final_list: list[Variant] = []
        for label in sorted(variant_to_label_map):
            target_muts = list(variant_to_label_map[label])
            final_list.append(Variant(label=variant_to_final_variant[label], mutations=target_muts))

        # Rounds: grouped by mutation count, steps sorted by label.
        prefix_len = len(self.variant_prefix)

        def _step_sort_key(step: tuple[str, str, str], prefix_len: int = prefix_len) -> tuple[int, str]:
            suffix = step[0][prefix_len:]
            number = int(suffix) if suffix.isdigit() else 0
            return number, step[0]

        round_list: list[ProtocolRound] = []
        for round_num in sorted(protocol_by_round):
            steps = sorted(protocol_by_round[round_num], key=_step_sort_key)
            round_steps = [
                ProtocolStep(
                    new_variant=step[0],
                    parent_variant=step[1],
                    mutations_added=step[2].split(", "),
                )
                for step in steps
            ]
            round_list.append(ProtocolRound(round_number=round_num, steps=round_steps))

        all_list = [Variant(label=name, mutations=list(muts)) for muts, name in used_variants.items()]

        return Protocol(
            title="Site-Directed Mutagenesis Protocol",
            variant_prefix=self.variant_prefix,
            existing_variants=existing_list,
            final_variants=final_list,
            rounds=round_list,
            all_variants=all_list,
            mode=self.mode,
        )
