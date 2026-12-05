# Lays the narration clips (tests/narrate.py) over the walkthrough video, each
# clip starting when its caption appears (captions.json from walkthrough.py),
# and encodes an MP4 with H.264 video and AAC audio.
#
# Usage: Rscript tests/narrate_mix.R <walkthrough_dir> <clip_dir> <out.mp4>

args <- commandArgs(TRUE)
wt <- args[1]; clips <- args[2]; out <- args[3]

caps <- jsonlite::fromJSON(file.path(wt, "captions.json"))
voice <- jsonlite::fromJSON(file.path(clips, "voice.json"))
caps$file <- voice$file[match(caps$text, voice$text)]
missing <- caps$text[is.na(caps$file)]
if (length(missing)) stop("no narration clip for: ", paste(missing, collapse = " | "))

inputs <- c("-i", file.path(wt, "walkthrough.webm"),
            as.vector(rbind("-i", file.path(clips, caps$file))))
delays <- sprintf("[%d:a]adelay=%d:all=1[a%d]", seq_len(nrow(caps)), round(1000 * caps$t), seq_len(nrow(caps)))
mix <- sprintf("%samix=inputs=%d:normalize=0:dropout_transition=0,loudnorm=I=-16[aout]",
               paste0("[a", seq_len(nrow(caps)), "]", collapse = ""), nrow(caps))
status <- system2("ffmpeg", c("-y", "-loglevel", "error", inputs,
                              "-filter_complex", shQuote(paste(c(delays, mix), collapse = ";")),
                              "-map", "0:v", "-map", "[aout]",
                              "-c:v", "libx264", "-preset", "slow", "-crf", "26", "-pix_fmt", "yuv420p",
                              "-c:a", "aac", "-b:a", "128k", "-shortest", "-movflags", "+faststart", out))
if (status != 0) stop("ffmpeg failed")
cat("written", out, "\n")
