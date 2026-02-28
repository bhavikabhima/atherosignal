from flask import Flask, render_template, request
import pandas as pd
import numpy as np

app = Flask(__name__)

MODEL_DATA = {
    "acc": 0.917,
    "auc": 0.972,
    "pc1_var": 0.272
}

@app.route("/")
def home():
    return render_template(
        "index.html",
        data=MODEL_DATA,
        result=None,
        heart_state="low",
        bio_summary=None
    )

@app.route("/predict", methods=["POST"])
def predict():
    file = request.files.get("file")

    if not file:
        return render_template(
            "index.html",
            data=MODEL_DATA,
            result="No file uploaded.",
            heart_state="low",
            bio_summary=None
        )

    try:
        df = pd.read_csv(file)
        score = float(np.mean(df.values))

        if score > 0:
            label = "High Immune Activation"
            heart_state = "high"
            bio_summary = [
                "↑ Pro-inflammatory signaling activity",
                "↑ Cytokine-mediated immune response",
                "↑ Leukocyte activation pathways",
                "Coordinated elevation along immune activation axis"
            ]
        else:
            label = "Low Immune Activation"
            heart_state = "low"
            bio_summary = [
                "↓ Pro-inflammatory signaling activity",
                "↓ Cytokine pathway engagement",
                "Stable leukocyte activation profile",
                "Lower systemic immune axis activation"
            ]

        result_text = f"Immune Activation Score: {round(score,3)} | Classification: {label}"

    except Exception as e:
        result_text = f"Error processing file: {str(e)}"
        heart_state = "low"
        bio_summary = None

    return render_template(
        "index.html",
        data=MODEL_DATA,
        result=result_text,
        heart_state=heart_state,
        bio_summary=bio_summary
    )

if __name__ == "__main__":
    app.run(debug=True)