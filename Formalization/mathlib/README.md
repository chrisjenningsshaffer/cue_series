# Mathlib layer

See `../README.md` for the build, the axioms and the coverage, and
`../Agentic_q-Series_and_Modular_Forms_with_Lean_notes.pdf` for the article with these declarations noted in its margin.
Every declaration here has a `-- Paper:` comment giving its place in the paper.

    lake exe cache get
    lake build                      # APT + APTMathlib
    lake build APTMathlib.Kernel    # optional, kernel-checked identities (build its files one at a time on < 16 GB)
