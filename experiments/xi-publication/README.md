# Actual-xi report publication

The published experiment persists a runtime record before writing a Markdown snapshot. A complete computation first records publication_unconfirmed. After the Markdown bytes and directory are synchronized, the final runtime record contains complete. The caller returns failure when the final runtime record cannot be persisted.

The native publication module installs a temporary file with mode 0600 and O_NOFOLLOW, flushes and syncs it, renames it, and syncs the parent directory. A pre-replacement failure preserves the previous destination. A directory sync failure can expose the new bytes. The component accepts external report files and requires a full Apple MPS prefix for reports inside the repository. Python 3.12 standard JSON serialization preserves the exact scientific Markdown and runtime format.

Cargo tests exercise before- and after-replacement failures, visibility and temporary symlinks. Native author comparisons check the historical report byte for byte, runtime bytes, Unicode, partial runs and refusal conditions. Verus verifies the publication, repository and error-state decisions.
