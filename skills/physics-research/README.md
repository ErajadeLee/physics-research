# Physics Research for Codex

Shi-Yu Li developed Physics Research in collaboration with Codex, OpenAI’s coding agent. The main goal is to make it easy for Codex to call local physics modules when analyzing particle physics models.

**PhysicsResearch-Codex-1.1.0rc7.zip** contains one [skill](SKILL.md). The skill tells Codex how to plan a study and explain the evidence. Five Python modules under `scripts/suite/` perform the calculations. The archive also contains SymPy 1.14.0 and mpmath 1.3.0 under `scripts/vendor/`.

## Install the Codex skill in three steps

If Codex already provides Python 3.10+ and NumPy `>=1.24,<3`, **you can skip installing Python, running pip and installing the wheel**.

1. **Download and extract** `PhysicsResearch-Codex-1.1.0rc7.zip`. Locate the `physics-research` folder containing `SKILL.md`, `agents/` and `scripts/`.
2. **Copy the entire `physics-research` folder** into `%USERPROFILE%\.codex\skills\` on Windows or `~/.agents/skills/` on macOS and Linux. If upgrading, move the old copy outside the skill directories first.
3. **Restart Codex** and open a new chat in your project. Type `$physics-research` or select **Physics Research** from the skills menu, then describe your model.

| Platform | Installed instruction file |
| --- | --- |
| Windows | `$HOME\.codex\skills\physics-research\SKILL.md` |
| macOS or Linux | `$HOME/.agents/skills/physics-research/SKILL.md` |

## Ask Codex

The calculations run locally without an internet connection, LLM or API key. Codex itself may connect to its AI service. Check its data settings before sharing unpublished inputs.

### Describe the fields in your prompt

**You can describe the fields and their representations in natural language.** You do not need to prepare a JSON file. Codex translates your description into a structured field table and passes it to the local calculation modules. The standalone CLI and Python API expect structured model inputs.

> $physics-research Start with the three-generation Standard Model. Add one complex scalar η, a color singlet and weak doublet with hypercharge +1/2 in the convention Q = T₃ + Y. Under a global Z₂ symmetry, η is odd and all Standard Model fields are even. Show me the field table you inferred, then compute only the one-loop gauge beta coefficients. Ask me if any assignment is unclear.

The inferred table should add exactly one complex scalar multiplet, `eta`, with representation $(1,2,+1/2)$ in the order $SU(3)_c\times SU(2)_L\times U(1)_Y$. This field table is a reference for checking what Codex passes to the solver. You can use the prompt alone.

```json
{
  "include_sm": true,
  "fields": [
    {"id": "eta", "spin": "scalar", "reality": "complex", "flavours": 1,
     "color": 1, "su2": 2, "y": "1/2", "z2": 1}
  ]
}
```

`include_sm` inserts the three-generation Standard Model with one Higgs doublet. All six Standard Model multiplets have even parity. The five fermion multiplets each have three generations and use left-handed Weyl fields. The added doublet brings the total to seven multiplet entries. In this format `su2` is the representation dimension and `z2` is an integer charge, with `1` for odd and `0` for even. The string `"1/2"` gives the exact hypercharge.

For $16\pi^2\,dg_i/d\ln\mu=b_i g_i^3$, expect `color = -7`, `weak = -3` and `Y = 7`. The additional doublet contributes $1/6$ each to $b_2$ and $b_Y$. **Check the actual field table as well as the numbers.** Reversing the sign of $Y$, changing the parity or adding a gauge singlet can leave all three coefficients unchanged. A `ready` plan alone cannot verify the interpretation.

For your own model, specify the group factors in order, each field's spin, reality, multiplicity, representations and charges, any discrete symmetries and the chirality convention for fermions. Codex should ask about assignments that materially affect the model and otherwise proceed with the requested work. To review the table first, add “Show me the field table and stop before calculating.”

### Optional manual check of the same input

If you want to reproduce the example outside the conversation, save the first JSON block as `fields.json` in your project. For a single task, save the following as `gauge.json`. The only change is the outer `model` key.

```json
{
  "model": {
    "include_sm": true,
    "fields": [
      {"id": "eta", "spin": "scalar", "reality": "complex", "flavours": 1,
       "color": 1, "su2": 2, "y": "1/2", "z2": 1}
    ]
  }
}
```

Use the launcher for your platform in [Optional terminal check](#optional-terminal-check). Replace `doctor` with one of the following argument lists.

| Goal | Arguments | Input |
| --- | --- | --- |
| Preview the default field-table study without running it | `report --model fields.json --plan-only` | Raw field table |
| Check the normalized fields when requested | `run inspect --inputs gauge.json` | Task inputs with `model` |
| Plan the gauge calculation | `plan gauge --inputs gauge.json` | Same task inputs |
| Calculate only the gauge coefficients | `run gauge --inputs gauge.json` | Same task inputs |

For the gauge-only prompt, Codex can validate the model and use the last two commands. No broader study is needed. The `inspect` output gives `summary.model` with Dynkin labels `[0, 0]` for the color singlet and `[1]` for the weak doublet. A planning-only request stops before any `run` command.

### Use an existing field table

If you already have a field table, give Codex its path in your project.

> $physics-research Read fields.json. Plan the required checks and list missing inputs. Stop before running calculations.

### Try a built-in example

> $physics-research Plan and run only the sm-gauge example. Explain the three coefficients and their normalization. Do not integrate the running.

English is the default. Ask explicitly for a Chinese or bilingual research report if needed. Use `report --language zh` or `report --language both` with the launcher for those views. Keep inputs and new report directories outside the installed skill.

## Optional terminal check

Run these commands from your project directory. The first checks the installation. The remaining two plan and run a Standard Model example.

**Windows PowerShell**

```powershell
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" doctor
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" plan gauge --example sm-gauge
& "$HOME\.codex\skills\physics-research\scripts\physics.ps1" run gauge --example sm-gauge
```

**macOS and Linux**

```sh
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" doctor
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" plan gauge --example sm-gauge
sh "$HOME/.agents/skills/physics-research/scripts/physics.sh" run gauge --example sm-gauge
```

Look for `status=ready` and `finite_group_count=312`. In `dependency_sources`, `sympy` and `mpmath` should read `bundled`, and `numpy` should read `host`. The example returns `color = -7`, `weak = -19/6` and `Y = 41/6`.

## If the launcher cannot find Python or NumPy

For the extracted ZIP, the launchers look for Python 3.10+ with NumPy `>=1.24,<3`. When `PHYSICS_PYTHON` is set, they try only that executable. Correct its path or unset the variable to resume automatic selection.

| System | Automatic search order for the ZIP |
| --- | --- |
| Windows | `$HOME\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe`, then the active virtual environment, `python` on PATH and `py -3` |
| macOS and Linux | `$HOME/.cache/codex-runtimes/codex-primary-runtime/dependencies/python/bin/python3`, then `bin/python` in that runtime, the active virtual environment, and finally `python3` and `python` on PATH |

If no compatible runtime is available, first look for an existing environment with both Python and NumPy. Otherwise, create a separate environment with Python 3.10+ and install `"numpy>=1.24,<3"` there. Python runs in isolated mode, so a user-site installation can be invisible. Set `PHYSICS_PYTHON` to the full interpreter path, then retry `doctor`. The skill supplies SymPy and mpmath. No changes to the Codex runtime are needed.

For a virtual environment called `.venv` in your project, use `$env:PHYSICS_PYTHON = "$PWD\.venv\Scripts\python.exe"` in PowerShell or `export PHYSICS_PYTHON="$PWD/.venv/bin/python"` in a POSIX shell. Ensure Codex can see this variable if you need the override in a Codex session.

If Windows blocks the PowerShell script and you have verified the source of the extracted files, run the check directly with the compatible Codex Python runtime. This leaves the execution policy unchanged.

```powershell
& "$HOME\.cache\codex-runtimes\codex-primary-runtime\dependencies\python\python.exe" -I -B -X utf8 "$HOME\.codex\skills\physics-research\scripts\physics.py" doctor
```

## Files and optional tools

- `agents/openai.yaml` supplies the display name and suggested prompt.
- The [PowerShell](scripts/physics.ps1) and [POSIX](scripts/physics.sh) launchers select an interpreter for the [local entry point](scripts/physics.py).
- `scripts/suite/examples/eta-study.json` is a **report contract** for the gauge-only example above. Pass its path to `report --inputs`. See `scripts/suite/examples/eta-report.md` for the reference output. For `plan gauge` and `run gauge` use the smaller `gauge.json` shown above.
- `scripts/suite/examples/sm-check.json` demonstrates a second report with the Standard Model. See `scripts/suite/physics_dispatch/REPORTING.md` for the workflow.
- Replace `doctor` with `mcp-config` in the command for your platform to print optional MCP settings. Run this after installation and review the settings before applying them.
- See `LICENSE`, `NOTICE`, `THIRD_PARTY.md`, `LicenseRef-UVBuilder-Snapshot.txt` and `CITATION.cff` in `scripts/suite/` for licensing, attribution and citation.

## Building from a source checkout

To run directly from source, use an existing environment with all dependencies in `requirements.txt`. Set `PHYSICS_PYTHON` to its interpreter to select it explicitly. In source mode the host supplies NumPy, SymPy and mpmath. Without an override, the source launchers check the active virtual environment, then PATH, then the Codex runtime.

Only the full repository includes the build tools. The source skill folder alone lacks the five modules and bundled libraries. In a separate Python 3.10+ build environment, run the following from the repository root.

```sh
python -m pip install --only-binary=:all: --require-hashes --no-deps -r tools/skill-requirements.txt
python -B tools/package_physics_skill.py
```

The first command may need access to a package index or local cache. The second writes `dist/PhysicsResearch-Codex-1.1.0rc7.zip`. Follow the installation steps above with this archive.
