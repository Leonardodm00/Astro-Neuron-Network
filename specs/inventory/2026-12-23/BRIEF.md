# Inventory scout brief

You draft one part of an inventory of a scientific code base (a Brian2 model
of a neuron-astrocyte network, its sweep drivers and its analysis). The
inventory will be used to give an identification code to EVERY equation and
EVERY implementation of an algorithm, so that any later change of one of them
is visible. You only read and report.

Checkout (read-only for you): /home/claude/leonardodm00/wt-inventory
Commit: 88de37e94536937e21a0a177d99029ddd454338b
Your scope: given in the message that sent you here (files and line ranges).
Your output file: given in the same message. Write nothing else anywhere,
except scratch files under a temporary directory of your own (mktemp -d).
Do not commit, do not push, do not edit any file of the checkout.

## What a unit is

- One unit per equation: one differential equation, one algebraic definition
  of a quantity, one update or event rule (a statement executed at a spike, a
  release, a threshold crossing, a regular step), one threshold, one reset,
  one refractory rule, one draw from a distribution, one estimator, one
  decision rule of an algorithm (a detection criterion, a selection, a
  normalisation).
- Or one unit per group of lines that would always change together (state the
  reason for grouping).
- A COUPLING between two parts is a unit of its own: the term by which one
  mechanism acts on another, the pathway from an event to a state variable of
  another object (for example a statement by which a presynaptic event
  changes a postsynaptic variable, a sum by which several sources drive one
  variable, a link table that decides who acts on whom).
- A formula that computes a derived parameter is a unit. A parameter VALUE or
  default is not a unit; list such tables once, as "parameter table", with
  their line range.
- The numerical scheme is a unit where it is chosen: the integration method,
  the time step, the order of operations within a step, the clipping or
  clamping of a variable.
- Plumbing has no unit: argument parsing, file reading and writing, logging,
  plotting, progress messages. When in doubt, list the lines as a unit and
  mark it "doubtful".

The whole of your scope must be partitioned: every line that computes
something which can reach a result belongs to exactly one unit; every other
range is listed under "Plumbing ranges". Completeness matters more than
polish.

## What to record for each unit

1. A proposed code stem `<AREA>-<OBJECT>`: AREA 2 to 4 capitals, OBJECT 2 to 6
   capitals or digits. Use the AREA named in your message unless a unit
   clearly belongs elsewhere. Stems must be unique within your file. (The
   revision number is added later.)
2. Name: a few words.
3. File, function or symbol, and line range at this commit.
4. Form in the code, one of: Python statements | a line of a Brian2 equations
   string | a statement of a Brian2 code string (on_pre, on_post, on_event,
   run_regularly, threshold, reset) | a C++ snippet in a string | shell
   arithmetic | a table of data | other (say what).
5. The exact line or lines, verbatim, in a code block (at most about 8 lines;
   if longer, the first two lines, the last line and the number of lines).
6. The equation or rule in mathematical form AS THE CODE IMPLEMENTS IT, every
   symbol named with its unit where the code gives one. Do not improve,
   simplify or correct it. If you cannot tell what a line computes, say so.
7. Where the project states it, if you find it: `specs/SPEC.md` (block
   number) or `docs/project/ANN_model_dossier/` (file and section). Otherwise
   "not found". Do not spend long on this.
8. Reached on the main path? The main path is
   `hpc/Phenomenological_finalv1/HPC_single_run.py` and
   `hpc/Phenomenological_finalv1/HPC_main_sweep.py`, in mode Neuronal
   (neurons and synapses only) and in mode Full (with astrocytes). Answer:
   Neuronal and Full | Full only | Neuronal only | not called from the main
   path | could not tell. Say how you checked (the call chain, or the grep).
9. Conditions: any option, argument, environment variable or branch that
   selects whether or how this unit applies, with its default.
10. An existing identification constant that labels it, if any (for example
    `ASYNC_RECEPTOR_SCHEME`, `SIC_SCHEME`, `ASTRO_IC_SCHEME`, `RNG_SCHEME`).
11. Notes: ambiguity, the same equation written in a second place (give the
    place), a comment in the code that disagrees with the code.

## Also list, in their own sections

- Switches: every option, argument, environment variable or constant that
  selects between two forms of an equation or algorithm; its default; what
  each value does; which units it touches.
- Duplicates: the same equation or algorithm written more than once.
- Not reached: units not called from the main path.
- Plumbing ranges: line ranges without a unit, with one word on what they do.
- Open questions: what you could not decide.

## Rules

- Do not judge whether an equation is scientifically right, and do not
  propose changes to the code.
- Do not take the meaning of a line from a comment or a document alone: read
  the line. If a comment and the code disagree, record both.
- Code inside strings (Brian2 equations, event code, C++ snippets, shell
  lines built by a script) is code: read it term by term.
- Report what you did not read, if anything, with the line ranges.

## Output file format (Markdown)

    # Inventory: <scope>
    Commit: <hash>. Lines read: <ranges>. Lines not read: <ranges or none>.
    ## Summary table
    | Stem | Name | File:lines | Symbol | Form | Reached | Existing label |
    ## Units
    ### <STEM> -- <name>
    (items 3 to 11)
    ## Switches
    ## Duplicates
    ## Not reached
    ## Plumbing ranges
    ## Open questions

Your final message, and nothing else: the path of your file; the number of
units; the stems, one per line with their names; the switches found; the
open questions.
