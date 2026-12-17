# CFDX AI Knowledge

This directory contains compact AI-oriented entry points into authoritative CFDX knowledge. It should not duplicate the complete documentation tree.

Each topic should identify the CFDX concept, authoritative source files, relevant implementation locations, tests/validation and important constraints.

Knowledge families: architecture, numerical, validation, GUI, TUI, workflows and references.

If knowledge conflicts with current code or authoritative documentation, the agent must flag the conflict and prefer current repository evidence after investigation.

## External scientific research

For nontrivial numerical or physical questions, consult [CFDX Knowledge](../../tools/knowledge/README.md) and issue #1272. Use public generic terms only, verify primary sources, compare competing methods and document a proposed solution with the [dossier template](../../tools/knowledge/SOLUTION_TEMPLATE.md). The optional scientific MCP is independent from local repository inspection; remote requests are disabled by default. If a provider fails, record the failure and continue local work. No retrieved result by itself qualifies an implementation or authorizes a merge.
