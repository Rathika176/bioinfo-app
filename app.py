from flask import Flask, render_template, request
from utils.bio import (
    global_alignment, codon_usage, transcribe,
    reverse_complement, find_orfs, translate,
    predict_secondary_structure
)
app = Flask(__name__)
@app.route("/", methods=["GET", "POST"])
def index():
    result = {}
    if request.method == "POST":
        seq1 = request.form.get("sequence1", "").replace("\n", "").replace(" ", "").upper()
        seq2 = request.form.get("sequence2", "").replace("\n", "").replace(" ", "").upper()
        if seq1 and seq2:
            result["alignment"] = global_alignment(seq1, seq2)
        if seq1:
            result["codon_usage"] = codon_usage(seq1)
            result["transcription"] = transcribe(seq1)
            result["reverse_complement"] = reverse_complement(seq1)
            result["translation"] = translate(seq1)
            result["orfs"] = find_orfs(seq1)
            # Secondary structure prediction from translated protein
            protein_seq = translate(seq1)
            result["secondary_structure"] = predict_secondary_structure(protein_seq)
    return render_template("index.html", result=result)
if __name__ == "__main__":
    app.run(debug=True)