import google.generativeai as genai
import os
import requests
import grpc



api_key = 'AIzaSyDEhWposi9hIXv17K0xV_Q8JOLI27vK28M'
genai.configure(api_key = api_key)

model = genai.GenerativeModel('gemini-1.0-pro-latest')#gemini-1.0-pro-latestgemini-1.5-pro-latest
chat = model.start_chat(history=[])
response = chat.send_message("打上你要問的問題")
#response = model.generate_content('打上你要問的問題')

print(response.text)