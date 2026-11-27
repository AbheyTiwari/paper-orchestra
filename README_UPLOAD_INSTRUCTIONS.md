# Exiton Research Materials for PaperOrchestra

This folder is intended to be uploaded into a fork/clone of the PaperOrchestra repository.

## Included
- `.github/workflows/generate-paper.yml`: manually triggered GitHub Actions workflow.
- `raw_materials/idea_sparse.md`: project idea, scope, objectives and hypotheses.
- `raw_materials/experimental_log.md`: reported progress, verification plan, limits and next steps.
- `raw_materials/research_context.md`: source-grounded background summary.
- `raw_materials/source_documents/`: uploaded project PDFs (context for the agents).

## Upload instructions
1. Fork/clone the Google Research PaperOrchestra repository.
2. Upload/merge the files and folders in this bundle into the **root of your PaperOrchestra repository**. Keep the existing upstream files.
3. Check that `templates/cvpr2025` exists in your fork. The workflow currently points to that template; change the workflow path if your repo uses another template.
4. In GitHub, open **Settings → Secrets and variables → Actions** and add:
   - `GEMINI_API_KEY` (required for the configured Gemini-based workflow)
   - `SEMANTIC_SCHOLAR_API_KEY` (optional, if supported/needed by your PaperOrchestra setup)
   - `OPENAI_API_KEY` (optional, only if you configure an OpenAI model)
5. Open **Actions → Generate Research Draft → Run workflow**.
6. Download the artifact named `paper-orchestra-output` from the run's summary.

## Notes
- First run keeps plotting off to reduce complexity and API spend.
- This workflow assumes upstream CLI arguments are compatible with the arguments shown. Check the CLI help in your fork if the upstream changes.
- The `cvpr2025` template is a convenience default, not a claim that this research is a CVPR submission.
- AI-generated drafts must be reviewed. Do not present invented experiments, unverified references, fabricated citations, or model-generated results as research evidence.
- The PDFs are included as background sources. Keep them if the repository's upload size is acceptable, or upload them separately if preferred.
