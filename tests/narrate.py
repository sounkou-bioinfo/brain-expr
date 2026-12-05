"""Renders one French narration clip per caption of tests/walkthrough.py with
Kyutai TTS 1.6B (en/fr), on CPU. Clips are cached by text, so only new or edited
captions are synthesised.

Usage: python tests/narrate.py <captions.txt> <clip_dir>
  <captions.txt>: one caption per line, plain text.
Writes <clip_dir>/<sha1>.wav per caption and <clip_dir>/voice.json, a list of
{"text", "file", "seconds"} read by walkthrough.py (to hold each caption as long
as its clip) and by tests/narrate_mix.R.

Requires: torch (CPU), moshi >= 0.2.6, sphn.
"""
import hashlib, json, os, re, sys

import numpy as np
import sphn
import torch
from moshi.models.loaders import CheckpointInfo
from moshi.models.tts import DEFAULT_DSM_TTS_REPO, DEFAULT_DSM_TTS_VOICE_REPO, TTSModel

VOICE = "unmute-prod-website/developpeuse-3.wav"

# Spoken forms of symbols the model would otherwise spell out or mispronounce.
SPOKEN = [(r"\bE(\d+)\.5\b", r"E \1 et demi"), (r"\bE(\d+)\b", r"E \1"), (r"\bP(\d+)\b", r"P \1"),
          (r"\bLhx6\b", "L H X 6"), (r"\bNkx2-1\b", "N K X 2 1"), (r"\bMyo9b\b", "Myo 9 B"),
          (r"\bRhoa\b", "Rho A"), (r"\bRac1\b", "Rac 1"), (r"\bCdc42\b", "C D C 42"),
          (r"\bRho GTPases\b", "petites G T Pases rô"), (r"\bGTPases\b", "G T Pases"),
          (r"\bAllen\b", "Alène"), (r"\bGEF\b", "G E F"), (r"\bGAP\b", "G A P"),
          (r"\bGDI\b", "G D I"), (r"\bPV\b", "P V"), (r"\bSST\b", "S S T"), (r"\bapp\b", "appli"),
          (r"\bISH\b", "I S H"), (r"\bMGE\b", "M G E"), (r"\bscRNA-seq\b", "single-cell RNA-seq"),
          (r" = ", " : "), (r"≈", "environ"), (r"→", ":"), (r"…", "."), (r"\+", " positif")]


def spoken(text):
    for pat, rep in SPOKEN:
        text = re.sub(pat, rep, text)
    return text


captions, clip_dir = sys.argv[1], sys.argv[2]
os.makedirs(clip_dir, exist_ok=True)
lines = [l.strip() for l in open(captions, encoding="utf-8") if l.strip()]

info = CheckpointInfo.from_hf_repo(DEFAULT_DSM_TTS_REPO)
tts = TTSModel.from_checkpoint_info(info, n_q=32, temp=0.6, device=torch.device("cpu"))
voice = tts.make_condition_attributes([tts.get_voice_path(VOICE)], cfg_coef=2.0)

index = []
for text in lines:
    key = hashlib.sha1((VOICE + "\n" + spoken(text)).encode()).hexdigest()[:16]
    path = os.path.join(clip_dir, key + ".wav")
    if not os.path.exists(path):
        entries = tts.prepare_script([spoken(text)], padding_between=1)
        result = tts.generate([entries], [voice])
        with tts.mimi.streaming(1), torch.no_grad():
            pcm = [np.clip(tts.mimi.decode(f[:, 1:, :]).cpu().numpy()[0, 0], -1, 1)
                   for f in result.frames[tts.delay_steps:]]
        sphn.write_wav(path, np.concatenate(pcm, axis=-1), tts.mimi.sample_rate)
        print("rendered", key, text[:60], flush=True)
    seconds = sphn.read(path)[0].shape[-1] / tts.mimi.sample_rate
    index.append({"text": text, "file": os.path.basename(path), "seconds": round(seconds, 2)})

with open(os.path.join(clip_dir, "voice.json"), "w", encoding="utf-8") as fh:
    json.dump(index, fh, ensure_ascii=False, indent=1)
print("clips:", len(index), "total seconds:", round(sum(i["seconds"] for i in index), 1))
