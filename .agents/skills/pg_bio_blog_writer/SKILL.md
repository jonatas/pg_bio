---
name: pg_bio_blog_writer
description: Standardizes the creation of highly enthusiastic, SEO-optimized blog posts for pg_bio discoveries, ensuring they include SQL, math (vector distances), rich biological context, practical applications, and local 3Dmol.js previews.
---

# pg_bio Discovery Blog Writer

Use this skill whenever documenting a new protein discovery made via `pg_bio` into the `ideia.me` Jekyll blog. 

## Requirements for Every Post

### 0. MANDATORY PRE-FLIGHT CHECK (Grep & Double Check)
* **CRITICAL:** Before you start drafting *any* new content, you MUST use terminal tools (`grep`, `rg`, etc.) to search the `_posts/` directory and double-check if this protein family, bait, or specific discovery has already been documented.
* If existing content is found: evaluate whether you should append to the existing post, cross-link the new discovery to the old post, improve the existing research with deeper insights, or simply ignore the prompt if it's completely redundant. Do NOT blindly create new posts without checking the existing blog ecosystem.

### 1. NO STATIC TEMPLATES (Dynamic Reasoning Required)
* **CRITICAL:** Do NOT use static text templates (e.g., "Unearthing [Family]..." or "As the pg_bio autonomous night pipeline continues...").
* You must use your reasoning capabilities to analyze the specific findings (the proteins, the organisms, the vector distances) and dynamically craft original, flowing prose for every single post. 
* Write naturally in a blog style that sounds like a real human (the author) sharing an exciting new discovery, adapting the structure and narrative to fit the actual biology of the discovery rather than filling in blanks in a pre-written paragraph.

### 1. File Naming & Appending Findings
* **MANDATORY JEKYLL FILENAME:** All new blog posts MUST be created with a date prefix in the filename format `YYYY-MM-DD-seo-friendly-slug.md` (e.g., `2026-10-01-mining-cellulase-dark-proteome.md`). This ensures Jekyll parses the date correctly.
* **APPENDING TO EXISTING POSTS:** If the user asks you to document a new finding for a protein family that already has an existing blog post, do NOT create a new file. Instead, open the existing post and append the new discovery (new headers, new 3Dmol.js blocks, new SQL tables) to the end, updating the frontmatter `date` to today if necessary.

### 2. Tone, SEO & Frontmatter (Targeting Bioinformatics Teams)
* **Enthusiastic yet Technical Tone:** The writing must be passionate but technically rigorous. You are writing for bioinformatics researchers, structural biologists, and data scientists.
* **SEO-Optimized Titles:** Create titles that combine a catchy hook with high-traffic bioinformatics keywords (e.g., "Vector Search in the Dark Proteome: Discovering Cold-Active Cellulase Orthologs").
* **SEO-Optimized Headers (H2/H3):** Instead of generic headers like "The Bait", use highly searchable structural biology headers (e.g., `## Structural Alignment: Mapping the Catalytic Cleft`, `## Evolutionary Divergence: Extremophile Orthologs`, `## pgvector SQL Query for Structural Homology`).
* **Technical Vocabulary:** Naturally weave in terms that researchers search for: *AlphaFold2 models, structural orthologs, RMSD, embeddings, vector search, extremophile enzyme engineering, catalytic triads*.
* Include strong keywords in the Jekyll `categories:` tag (e.g., `bioinformatics`, `pgvector`, `machine-learning`, `structural-biology`, `alphafold`).
* Use `<!--more-->` after a keyword-rich introduction paragraph to ensure the blog index preview is SEO-friendly.

### 2. Deep Dive: Dynamic Reasoning on Biology
* **Analyze the Bait:** Do not just list the function; weave a narrative around *why* the bait's role is fascinating in its native ecosystem. What makes it biologically significant?
* **Analyze the Discovery (Orphan):** Use reasoning to bridge the gap between the well-studied bait and the unknown orphan. Contrast their environments, taxonomy, or predicted structures.
* **MANDATORY RESEARCH & INSIGHT:** You must look up the exact taxonomy/organism and function for both the Bait and the Discovery (e.g., using UniProt API or web search). Do not just state facts—synthesize them into a compelling hypothesis about how the orphan might have evolved or adapted.

### 3. Practical Applications: Extrapolating the Future
* Instead of generic suggestions (like a bulleted list of biotechnology/medicine), dynamically reason about *specific* real-world applications based on the organism's extremophile traits or unique environment.
* Tell a story about how discovering this exact protein variant could solve a real problem (e.g., a specific industrial hurdle, a new bioremediation technique), linking it back to the unique properties implied by its origin.

### 4. The Math & The SQL (SQL-First & Scientist DSL Only)
* Always include the exact `pg_bio` SQL query used to find and validate the protein. Highlight the vector distance `<=>`, the hybrid sequence operator `<~>`, spatial/pocket operators (`<->`, `@>`), SQL aggregates (`GROUP BY` / `FILTER` / `HAVING`), and the Scientist DSL (`shell.water()`, `shell.protein_sidechains()`, `metal.zn(2)`, `(s).without(shell.water()).cone()`).
* **CRITICAL SQL STYLE RULE:** NEVER embed raw 80-column ASCII `PDB` text literals (`'HETATM 1 ZN ...'`) inside analytical `FROM` function calls in blog posts. Use official extension catalog reference fixtures (e.g., `shell.zn_his3_water()`), typed constructors (`bio_vec3(...)` in `VALUES`), or clean relational queries against `proteins` / `protein_structures`.
* Include a Markdown table showing the Bait, the Discovery, the Vector Distance, and the Hybrid Score.
* Explain the vector distance. (e.g., "A distance of 0.068 means the 3D backbone is almost mathematically identical!").

### 5. Interactive 3Dmol.js Validation & Chemistry Teaching
* **CRITICAL RULE:** Do NOT link to external AlphaFold or PDB URLs in the 3Dmol.js viewer, and do NOT include a duplicate `<script src=".../3Dmol-min.js">` tag inside the post body (`_layouts/post.html` already loads `/assets/js/3dmol.js` and `/assets/js/pg_bio_sync.js`).
* You MUST verify or download representative `.pdb` files from RCSB PDB or AF DB into `/Users/jonatas/code/ideia.me/assets/models/` and confirm every referenced filename exists on disk (`resp.ok`).
* Put the Bait and the Discovery side-by-side using the flexbox/grid layout, colored differently (e.g., cyan vs magenta).
* **MANDATORY TEACHING INJECTION:** Include an interactive `<script>` block and accessible `role="toolbar"` UI (`[aria-pressed="true"]` CSS state) with buttons (e.g., "Highlight Conserved Core", "Highlight Adaptations"). Keep explicit `[viewerLeft, viewerRight]` references when using `$3Dmol.createViewer(...)` (only re-running `removeAllModels()` / `addModel()` when the `<select>` protein pair changes, not on view-mode button clicks!). If using declarative `.viewer_3Dmoljs` autoload divs, note `$3Dmol.viewers` is an Object (`Object.values(window.$3Dmol.viewers)`).
* The JS must use methods like `.setStyle()` and `.addLabel()` to highlight specific chemical features (e.g., active sites, hydrophobic cores, acidic surfaces).
* **DYNAMIC LEARNING PARAGRAPHS:** When a user clicks a button, a hidden text `div` below the buttons must dynamically update with a paragraph explaining *what the chemistry means* (e.g., explaining what a conserved active site is, or why acidic shells help in salt flats). Always use this to teach real chemistry!

### 6. The Learning/Conclusion: Future Research Ideas
* Instead of a generic conclusion, you MUST end the post with a dedicated section (e.g., `## The Horizon: Future Research Ideas`) that deeply reflects on the differences between the Bait's and the Discovery's environments.
* Use this exact logical framework to brainstorm practical ideas: *"The Bait can do [Function X] but fails when [Condition Z/Limitation], whereas our new Discovery might do [Function X] under [Extreme Condition A], making it perfect for [Specific Industrial/Medical Application Y]."*
* Provide a bulleted list of 2-3 highly specific, actionable research ideas or industrial pipelines where this newly discovered protein variant could be slotted in immediately by researchers.
* Synthesize what this means for computational biology and remind the reader of the immense power of native PostgreSQL multiomics engines scanning millions of vectors in milliseconds.

### 7. Interactive 3Dmol.js Features (Built-in)
* Mention to the user that the blog features an interactive 3D plugin (`pg_bio_sync.js`) loaded globally in `_layouts/post.html`.
* Both side-by-side 3D viewers mirror each other's camera motion (rotate, pan, and zoom/scroll together) automatically by default—no double-click required.
* The user can click any fragment on one protein, and it will automatically highlight the matching residue (across all complex chains!) on the opposite protein by swapping colors.

### 8. MANDATORY POST-CREATION LINKING (Chat Response, Unified UI & Shared Footer)
* **Always Link the New File in Your Response:** Whenever you create or update a blog post in `/Users/jonatas/code/ideia.me/_posts/YYYY-MM-DD-slug.md`, you MUST always provide a clickable markdown file link (`[YYYY-MM-DD-slug.md](file:///Users/jonatas/code/ideia.me/_posts/YYYY-MM-DD-slug.md)`) and its Jekyll permalink (`https://ideia.me/slug`, since `_config.yml` uses `permalink: /:title`) in your response to the user.
* **Register the New Post in the Unified Bio-Pipelines UI (`IDEIAME_BLOG_POSTS`):** Always add the new blog post entry (`date`, `slug`, `url`, `title`, `pair`, `pipeline`, `compare_url`, `cards_url`) to `IDEIAME_BLOG_POSTS` in `/Users/jonatas/code/bio-pipelines/base/discovery_routes.py` so the post is automatically linked on `/telemetry#blog-posts-section` and displays an `📖 ideia.me Post ↗` badge on its featured protein cards in `/cards`.
* **Cross-Link in `_includes/pg_bio_promo.md`:** Add the new post's `/slug` link to `/Users/jonatas/code/ideia.me/_includes/pg_bio_promo.md` so all other `pg_bio` and `bio-pipelines` posts cross-link to the new discovery.
* **Sync Scientist Pipeline Dossiers & Living Notebooks (`pipeline_dossiers.py`):** Add the post (and any companion `.ipynb` notebook) to `PIPELINE_BLOG_REGISTRY` / `COMPANION_EXPERIMENTS_MAP` in `/Users/jonatas/code/bio-pipelines/base/pipeline_dossiers.py`, enrich any new pipelines listed by `--list-pending`, and run `PYTHONPATH=/Users/jonatas/code/bio-pipelines/base /Users/jonatas/code/bio-pipelines/.venv/bin/python3 /Users/jonatas/code/bio-pipelines/base/pipeline_dossiers.py --llm --write-notebooks --list-pending` so every pipeline's Help Guide and `.ipynb` notebook stay current.
