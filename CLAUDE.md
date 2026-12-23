IDE open/closed structure analysis

I'm a chemistry undergrad relearning Python after switching from CS. This project is for learning: explain structural-biology concepts and code choices as you go.

Rules

Before writing code for a new step, outline the plan and wait for my OK.
I write these functions myself: dihedral_deg, rotation_angle_deg, min_distance. Leave them as TODO(human) and review my code rather than rewriting it.
Review my code; don't silently rewrite it.
If you state a fact about IDE (domain boundaries, residue roles), tell me which paper or figure it comes from so I can verify it.
Project facts

Stack: Python 3, Biopython, NumPy, pandas, Matplotlib, pytest.
Domain boundaries live in src/domains.py (from Mancl et al. 2026, Fig. 1A).
Raw structures go in data/ (gitignored); figures in figures/; tables in results/.
Run tests with: python -m pytest
