#!/usr/bin/env python3
# server.py
# Description: MCP server (official Python SDK, mcp 2.x) that exposes the query functions of queries.py
#              as read-only tools over stdio. The tools are thin wrappers: they add the descriptions
#              the model reads, hide the database path, and turn a ValueError (an argument that names
#              nothing in the database) into a ToolError, the only kind of error whose message the SDK
#              passes on to the model, so it can correct itself.
# Author: Victor M. Gonzalez Ramos
# Date: 2026-11-18
# Version: 1.0
#
# Usage: python agent/server.py      (started by an MCP client, which talks to it over stdin/stdout)
# The database is agent/results.db (build_db.py), or the file named by the environment variable RESULTS_DB.

import os
from pathlib import Path
from typing import Annotated, Any, Literal

from mcp.server.mcpserver import MCPServer
from mcp.server.mcpserver.exceptions import ToolError
from mcp_types import ToolAnnotations
from pydantic import Field

import queries

DB = Path(os.environ.get("RESULTS_DB", queries.DB))
READ_ONLY = ToolAnnotations(readOnlyHint=True)
Rows = list[dict[str, Any]]

server = MCPServer(
    "phylogeny-results",
    instructions="Results of a fungal phylogenomics project: 150 cohort genomes (plus 16 shadow genomes) and "
                 "the sugar transporter gene family (Pfam PF00083): its members, OrthoFinder orthogroups, "
                 "characterized reference proteins and their substrates, subfamilies, and a structure-based "
                 "concept test. Answer from the tools only.")


def run(query, *args, **kwargs) -> Rows:
    """Calls a query function on the server's database; a ValueError becomes a ToolError."""
    try:
        return query(*args, db=DB, **kwargs)
    except ValueError as error:
        raise ToolError(str(error)) from error


@server.tool(annotations=READ_ONLY)
def genome_info(
        name: Annotated[str, Field(description="A portal (exact, e.g. 'Aspni_NRRL3_1') or part of a species name "
                                               "(case-insensitive, e.g. 'aspergillus niger')")]) -> Rows:
    """Finds genomes by portal or species name. Returns taxonomy (phylum to order), role (cohort or shadow;
    only the 150 cohort genomes have family results), assembly statistics (size, contigs, N50, GC) and BUSCO
    completeness of the proteome (1,122 fungi_odb12 markers). Use it first to turn a species name into a
    portal for the other tools."""
    return run(queries.genome_info, name)


@server.tool(annotations=READ_ONLY)
def members_per_genome(
        group_by: Annotated[Literal["portal", "phylum", "subphylum", "class", "order"],
                            Field(description="Count per genome (portal) or per taxonomic group")] = "portal",
        portal: Annotated[str | None, Field(description="Only this genome (a portal, see genome_info)")] = None,
        subfamily: Annotated[str | None, Field(description="Count members of this subfamily (e.g. 'mal', 'hexose') "
                                                           "instead of the whole family")] = None) -> Rows:
    """Counts sugar transporter family members in the 150 cohort genomes, per genome or per taxonomic
    group, with the number of genomes and the mean per genome. Genomes without members count as zero.
    With subfamily, counts only that subfamily's members. Sorted by members, most first."""
    return run(queries.members_per_genome, group_by, portal, subfamily)


@server.tool(annotations=READ_ONLY)
def orthogroup_summary(
        orthogroup: Annotated[str, Field(description="An OrthoFinder orthogroup ID, e.g. 'OG0000008'")]) -> Rows:
    """Summarises one orthogroup: all genes and the family members among them, genomes, phyla, the reference
    proteins anchored in it (their own gene is in the orthogroup), the orphan references (no gene of their
    own in the cohort) whose nearest cohort protein is in it, and its members per subfamily. Empty if the
    orthogroup has no family members."""
    return run(queries.orthogroup_summary, orthogroup)


@server.tool(annotations=READ_ONLY)
def characterized_by_substrate(
        substrate: Annotated[str, Field(description="A substrate, e.g. 'D-xylose', 'cellobiose', 'hexose'")],
        match: Annotated[Literal["term", "label"],
                         Field(description="'term': the wording of the source (exact, case-insensitive; "
                                           "'D-glucose' does not include proteins annotated only as 'hexose'). "
                                           "'label': broader groups (e.g. 'D-glucose' includes 'hexose', "
                                           "'uronic acids')")] = "term") -> Rows:
    """Lists the characterized (experimentally tested) reference proteins with a substrate: species,
    protein name, all its substrates, anchor status, its gene in the cohort (null for orphans, which have
    none), orthogroup and subfamilies. An unknown substrate gives an error listing the valid ones."""
    return run(queries.characterized_by_substrate, substrate, match)


@server.tool(annotations=READ_ONLY)
def protein_info(
        protein_id: Annotated[str, Field(description="A tree ID: '<portal>-<proteinId>' for a family member "
                                                     "(e.g. 'Aspni_NRRL3_1-235'), or an orphan reference "
                                                     "ID (e.g. 'Aspnid-CltA')")]) -> Rows:
    """Describes one protein of the sugar transporter family: its genome and phylum, orthogroup, HMM
    coverage, subfamilies and the reference proteins anchored to it. Empty if the ID is not in the family."""
    return run(queries.protein_info, protein_id)


@server.tool(annotations=READ_ONLY)
def structure_evaluation(
        analysis: Annotated[Literal["structure_trees", "pocket_trees", "pocket_distances"] | None,
                            Field(description="structure_trees: Foldseek trees vs the sequence tree; "
                                              "pocket_trees and pocket_distances: binding-pocket residues")] = None,
        method: Annotated[str | None, Field(description="One method, e.g. 'sequence_ml', 'structure_lddt', "
                                                        "'pocket_core'")] = None,
        per_substrate: Annotated[bool, Field(description="Give the clade purity of each substrate instead "
                                                         "of the summary")] = False) -> Rows:
    """Results of the structure concept test on 170 characterized sugar transporters: does structure or
    binding-pocket similarity group them by substrate better than the sequence tree (method sequence_ml)?
    nn_share is the share whose nearest neighbour shares a substrate, nn_chance the same with shuffled
    labels, nn_p its p-value. For pocket_distances, nn_p_vs_sequence_ml and nn_p_vs_random_columns test
    the pocket against the sequence tree and random columns; cross_* is the same among transporters
    less than 40% identical."""
    return run(queries.structure_evaluation, analysis, method, per_substrate)


if __name__ == "__main__":
    server.run()   # stdio
