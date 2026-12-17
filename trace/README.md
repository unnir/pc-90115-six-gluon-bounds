# Redacted research trajectory

The [Codex tool export](codex.jsonl) contains 195 selected research actions with their original UTC timestamps on 17 December 2026. Each line is a JSON object with the tool, input, start and end times and text output. The 84 numbered command logs contain the longer outputs of runs 036–119. Numbering follows the working directory. Earlier numbers concern other problems and are omitted.

The export covers the prior-result search, attempted circuit improvements, line experiments, intermediate proofs, rank computations, a corrected symmetry test and the final strengthening to ten gates. See the [research log](../log.md) for a chronological reading guide.

The export is limited to the public research work. It excludes conversation, unrelated tasks, machine configuration, local paths and identifiers, account information and most repeated file displays. Some public source excerpts were omitted. Asynchronous runs use substituted identifiers. Some output was truncated by the original tool. A later numbered run may correct or supersede an earlier one.

## Reading the exported calls

The JavaScript helpers reference the task workspace. The following names describe the recorded operations.

| Helper | Operation |
| --- | --- |
| `r5` | Run a shell command at the workspace root |
| `w5`, `sw5` | Write a file, or write under the submission folder |
| `rec5` | Record a UTC start time, the command, combined output and end time |
| `p5` | Collect output from a running command |
| `logs5` | Append a dated work-log entry |
| `tex5`, `sect5`, `d5w`, `t5pdf` | Write manuscript or checker sections and render the paper |
| `tmp/py` | Local Python 3.12 environment used for exploratory calculations |

The temporary experiments used additional packages including NumPy and python-flint. Draft files and temporary executables changed over time. For a clean reproduction use `python3 -IBS verify.py` at the [repository root](../README.md). No action in this trace needs to be replayed.
