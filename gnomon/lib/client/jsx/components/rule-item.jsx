import React, {useState, useEffect, useCallback, useReducer} from 'react';

const RuleItem = ({name}) => {
  let [ background, border ] = [ '#ffe3ad', '2px solid gold' ];
  if (name == '.n') {
    background = '#85ff85';
    border = '2px solid #00d900';
  } else if (name[0] == ".") {
    background = '#fcc';
    border = '2px solid #c88';
  } else if (name == 'SEP') {
    background ='#ccc';
    border = '2px solid #888';
  }
  return <span style={{
    padding: '2px',
    marginRight: '4px',
    borderRadius: '4px',
    background,
    border,
  }}>{name}</span>
}

export default RuleItem;
