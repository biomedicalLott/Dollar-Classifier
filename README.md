# Dollar Classifier
 
A MATLAB implementation of the $1 Unistroke Recognizer for user interface prototypes. It classifies hand-drawn shapes by template matching, using one example per gesture.
 
<p><img src="https://i.imgur.com/LqCuRsD.png"/></p>
 
## Overview
 
The classifier compares a drawn gesture with saved templates and returns a match score. The app also lets you create new templates from your own drawings and test the classifier.
 
Each drawing is rotated and scaled to a fixed size before it is saved as a template. You can view your templates on the right side of the app.
 
<p><img src="https://i.imgur.com/Ake2hLp.png"/></p>
 
The current set includes 13 gestures: the digits 0 to 9, plus arrow, square, and triangle.
 
## Requirements
 
- MATLAB. The app was last saved in R2022a. The app metadata lists R2018a as the minimum supported release, but I have only tested it in R2022a.
- MATLAB App Designer, included with MATLAB.
 
## Running the App
 
1. Open `rLott_Dollar_App.mlapp` in MATLAB.
2. Click **Run**.
3. Draw a shape in the drawing area on the left.
4. Click **Classify**.
5. Click **Clear** before your next drawing so the old stroke does not affect the next result.
 
<p><img src="https://i.imgur.com/ICyFHnz.png"/></p>
 
Classification returns a score. The score is not normalized, so it can be positive or negative.
 
## Known Limitations
 
- The MATLAB app is slow to take mouse input, so drawing and classification are not truly real-time.
- Match results can change from one computer to another, since the app's speed and input handling depend on the machine.
 
## Files
 
- `rLott_Dollar_App.mlapp`: the App Designer app.
- `drawnObj.m`: the class that stores a drawn shape and computes its features.
- `template_*.mat`: the saved template for each gesture, with its points. The classifier compares drawings against these.
- `templateDict.csv`: the index of saved templates. The app reads it at startup and adds a name each time you save a new template.
 
## License
 
See [LICENSE](LICENSE).
